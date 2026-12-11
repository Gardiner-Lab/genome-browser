"""
Track upload: ``POST /api/genomes/<id>/tracks`` — routing and the direct-store
path.

This module owns the *write* side of a genome's Track_Library, the sibling of
``genomes.py`` (which owns the reads). It is wired by :func:`register_tracks`,
called once from the app factory, exactly like ``register_genomes`` and
``register_figures``, so the factory stays a thin wiring layer and this module
and ``genomes.py`` never have to edit the factory body at the same time.

The one endpoint here accepts a track file for a reference genome, decides what
kind of track it is from the uploaded filename, and routes it (Requirement 4.6):

- **BigWig** — the direct-add coverage path. The file is written to a scratch
  location, its chromosome header is read (``readers.read_bigwig_header``) and
  checked against the genome's ``chrom_sizes`` by ``align.check_alignment``. On
  rejection (a chromosome name that does not match, Requirement 3.4, or a
  coordinate past a chromosome's end, Requirement 3.5) **nothing is persisted**:
  no ``tracks`` row and no stored file remain, and the alignment error naming
  every offender is returned. On acceptance the BigWig is moved under
  ``tracks/<id>/`` and a ``tracks`` row is created with ``type='bigwig'`` and
  ``track_status='ready'`` (Requirements 3.3, 4.1).

- **BED / GFF / GFF3** — the Feature_Track direct-store path. The file is stored
  under ``tracks/<id>/`` and a ``tracks`` row is created with ``type='bed'`` or
  ``type='gff'`` and ``track_status='ready'`` (Requirement 4.2). These formats
  carry no coordinate system the module validates on upload; they are stored
  as-is and read on demand by the region/export endpoints.

- **BAM / wig** — the conversion inputs. These are *not* stored directly and are
  *not* converted here: the module streams the upload straight to
  ``scratch/<job_id>/input.{bam,wig}`` (never into memory), enforcing the
  ``MAX_BAM_GB`` ceiling before any row is written, then creates a
  ``converting`` track and commits a ``queued`` ``conversion_jobs`` row through
  :func:`_enqueue_conversion` and ``conversion_queue.enqueue`` before returning
  202. The separate Conversion_Worker (task 9) later claims that job
  (``conversion_queue.claim_next_job``) and drives the track to ``ready`` or
  ``failed``. An oversize upload is rejected with no track, no job, and no
  scratch left behind (Requirement 13.14).

- **Anything else** — rejected with the supported-formats list
  (``readers.supported_formats_message``), Requirements 4.4 and 4.6.

Every created track is owned by the member's current lab (``Owner_Lab``) and
starts at ``Visibility='lab_only'`` (Requirements 4.1, 4.2, 4.3). Identity is
proxy-trusted via :func:`identity.require_member`; the genome must exist and be
viewable or the endpoint answers 404, the same guard the read endpoints use so
a member learns nothing about genomes outside their reach.

The 401 for an absent member is handled by the ``identity.Unauthenticated``
error handler already registered in ``genomes.py`` (the app shares one handler
for the whole module); this module does not re-register it and instead relies on
that handler.
"""

import gzip
import json
import re
import shutil
import sqlite3
import uuid
from pathlib import Path

from flask import Flask, current_app, has_request_context, jsonify, request, send_file

import access
import signal_kind
import align
import chrom_names
import conversion_queue
import db
import feature_index
import identity
import labs_reader
import motifs
import readers
import regions
import serving
import sharing

# One gigabyte in bytes, for turning the MAX_BAM_GB ceiling into a byte limit.
_BYTES_PER_GB = 1024 ** 3


def register_tracks(app: Flask) -> None:
    """
    Wire the track-upload endpoint onto the application.

    Called from ``create_app`` with a single line, mirroring
    ``register_genomes``/``register_figures``. Keeping the registration here
    lets this module own the upload route without touching the factory body or
    ``genomes.py``.
    """

    @app.route('/api/genomes/<genome_id>/tracks', methods=['POST'])
    def upload_track(genome_id):
        """
        Upload a track to a reference genome, routing by detected format.

        Requires a signed-in member, a viewable existing genome, a track name,
        and a supported file format. BigWig is alignment-checked then stored;
        BED/GFF/GFF3 are stored directly as feature tracks; BAM/wig branch to
        the conversion hook; an unsupported format is rejected with the list of
        supported formats. (Requirements 3.3, 3.4, 3.5, 4.1–4.6.)
        """
        member = identity.require_member()

        # A track name is required; an upload with no name is rejected before
        # any file is touched (Requirement 4.5).
        name = (request.form.get('name') or '').strip()
        if not name:
            return jsonify({'error': 'A track name is required.'}), 400

        upload = request.files.get('file')
        if upload is None or not (upload.filename or '').strip():
            return jsonify({'error': 'A track file is required.'}), 400
        # A malformed DOI or GEO accession is refused before the file is read.
        try:
            upload_source(request.form)
        except ValueError as exc:
            return jsonify({'error': str(exc)}), 400

        # Detect the format from the filename before reading the (possibly huge)
        # body. An unknown format is rejected with the supported-formats list
        # (Requirements 4.4, 4.6).
        fmt = readers.detect_format(upload.filename)
        if fmt is None:
            return jsonify({
                'error': 'Unsupported track file format. '
                         + readers.supported_formats_message(),
            }), 400

        data_root = Path(current_app.config['DATA_ROOT'])
        conn = db.connect(data_root / 'genome.db')
        try:
            genome = _load_genome(conn, genome_id)
            if genome is None or not access.can_view_genome(member, genome, conn):
                # Same 404 whether the genome is absent or merely unviewable, so
                # a member learns nothing about genomes outside their reach.
                return jsonify({'error': 'Reference genome not found'}), 404

            # A track is the uploader's lab's; a lab admin may instead add it to
            # a suite reference genome as a suite track, which every member sees.
            owner_lab, refused = _track_owner(member, genome, request.form.get('suite_track'))
            if refused:
                return refused
            if not owner_lab:
                return jsonify({
                    'error': 'You must belong to a lab to upload a track.',
                }), 400

            if fmt == 'bigwig':
                return _add_bigwig(conn, data_root, genome, member, owner_lab,
                                   name, upload)
            if fmt in readers.DIRECT_STORE_FORMATS:  # bed / gff
                return _add_feature_track(conn, data_root, genome, member,
                                          owner_lab, name, fmt, upload)
            if fmt in readers.CONVERSION_FORMATS:  # bam / wig
                return _enqueue_conversion(conn, data_root, genome, member,
                                           owner_lab, name, fmt, upload)
            # Defensive: detect_format only returns known keys, so this is
            # unreachable, but keep the supported-formats contract explicit.
            return jsonify({
                'error': 'Unsupported track file format. '
                         + readers.supported_formats_message(),
            }), 400
        finally:
            conn.close()

    @app.route('/api/genomes/<genome_id>/tracks/from-sequence', methods=['POST'])
    def track_from_sequence(genome_id):
        """
        Mark a sequence on the genome: a feature track of everywhere it occurs.

        ``{"name": "CRISPR guides", "sequences": "sgRNA1 GACG...\nsgRNA2 TTCG...",
        "experiment": "...", ...}``. Each line is one sequence, optionally named;
        IUPAC codes are allowed. Both strands are searched, and the hits are kept
        as an ordinary BED track of the member's lab, ready at once. A sequence
        that is nowhere on the genome makes no track (400), so an empty one is
        never left behind. This is for guides, primers and anything else the gene
        annotation does not name.
        """
        member = identity.require_member()
        body = request.get_json(silent=True) or {}
        name = (body.get('name') or '').strip()
        if not name:
            return jsonify({'error': 'A track name is required.'}), 400
        try:
            queries = motifs.parse_queries(str(body.get('sequences') or ''), name)
            source = {f: clean(body.get(f)) for f, clean in TRACK_FIELDS.items()}
        except ValueError as exc:
            return jsonify({'error': str(exc)}), 400

        data_root = Path(current_app.config['DATA_ROOT'])
        conn = db.connect(data_root / 'genome.db')
        try:
            genome = _load_genome(conn, genome_id)
            if genome is None or not access.can_view_genome(member, genome, conn):
                return jsonify({'error': 'Reference genome not found'}), 404
            owner_lab, refused = _track_owner(member, genome, body.get('suite_track'))
            if refused:
                return refused
            if not owner_lab:
                return jsonify({'error': 'You must belong to a lab to add a track.'}), 400
            chroms = _chrom_sizes(conn, genome['id'])
            fasta = serving.reference_path(data_root, genome['id'])
            if not fasta.exists():
                return jsonify({'error': "This genome's sequence is not ready yet."}), 503
            estimate = motif_seconds(queries, chroms)
            if estimate > INLINE_MOTIF_SECONDS:
                import analysis
                analysis.ensure_schema(conn)
                busy = conn.execute(
                    "SELECT count(*) FROM analysis_jobs WHERE member = ? AND state IN ('queued', 'running')",
                    (member,)).fetchone()[0]
                if busy >= 3:
                    return jsonify({'error': 'You have three jobs waiting already: let them finish first.'}), 429
                # The estimate is kept so My jobs on the dashboard can show how far along it should be.
                params = {'name': name, 'sequences': body.get('sequences') or '',
                          'owner_lab': owner_lab, 'estimate_seconds': round(estimate), **source}
                job_id = analysis.enqueue(conn, genome['id'], member, owner_lab, 'motif', params)
                ahead = conn.execute("SELECT count(*) FROM analysis_jobs WHERE state IN ('queued', 'running') "
                                     'AND id <> ?', (job_id,)).fetchone()[0]
                conn.commit()
                return jsonify({
                    'queued': True, 'job_id': job_id, 'ahead': ahead,
                    'sequences': len(queries), 'genome_mb': round(sum(chroms.values()) / 1e6),
                    'estimate_seconds': round(estimate),
                    'message': motif_wait_message(queries, chroms, estimate),
                }), 202
            try:
                result = build_motif_track(conn, data_root, genome, owner_lab, member, name, source,
                                           queries, chroms, fasta)
            except OSError as exc:
                return jsonify({'error': f"The genome's sequence could not be read: {exc}."}), 503
            except MotifNotFound as exc:
                return jsonify({'error': str(exc), 'found': 0}), 400
        finally:
            conn.close()
        return jsonify(result), 201

    @app.route('/api/tracks', methods=['GET'])
    def search_tracks():
        """
        Tracks on every genome the member may view, by name, experiment or
        genome (``?q=``; every word must match): what the Lab Notebook offers
        to link a page to. ``{"tracks": [{id, name, type, genome_id, genome,
        experiment}]}``, at most 30, the newest first.
        """
        member = identity.require_member()
        words = (request.args.get('q') or '').lower().split()
        conn = db.connect(Path(current_app.config['DATA_ROOT']) / 'genome.db')
        try:
            rows = conn.execute(
                'SELECT t.*, g.name AS genome_name, g.owner_lab AS genome_owner_lab, '
                '       g.genome_visibility AS genome_visibility FROM tracks t '
                'JOIN reference_genomes g ON g.id = t.genome_id '
                "WHERE t.track_status = 'ready' ORDER BY t.created_at DESC, t.name COLLATE NOCASE").fetchall()
            genomes_seen = {}
            found = []
            for row in rows:
                text = ' '.join((row['name'] or '', row['experiment'] or '', row['genome_name'] or '',
                                 row['citation'] or '', row['doi'] or '', row['geo'] or '')).lower()
                if not all(w in text for w in words):
                    continue
                if not access.can_view_track(member, row, conn):
                    continue
                gid = row['genome_id']
                if gid not in genomes_seen:
                    genome = conn.execute('SELECT * FROM reference_genomes WHERE id = ?', (gid,)).fetchone()
                    genomes_seen[gid] = genome is not None and access.can_view_genome(member, genome, conn)
                if not genomes_seen[gid]:
                    continue
                found.append({'id': row['id'], 'name': row['name'], 'type': row['type'], 'genome_id': gid,
                              'genome': row['genome_name'], 'experiment': row['experiment'],
                              'citation': row['citation'], 'geo': row['geo']})
                if len(found) >= 30:
                    break
        finally:
            conn.close()
        return jsonify({'tracks': found})

    @app.route('/api/tracks/<track_id>', methods=['GET'])
    def track_detail(track_id):
        """
        A track's metadata, including its status and any failure reason.

        A member may read a track's metadata when they could view it
        (``access.can_view_track``, which requires ``track_status='ready'``) OR
        when they belong to the Owner_Lab — so the owning lab can watch its own
        ``converting`` or ``failed`` track and read the recorded error for
        status reporting even though such a track is viewable by no one
        (Requirement 13.19). When neither holds the same 404 is returned whether
        the track is absent or merely out of reach, so a member learns nothing
        about tracks outside it. The body carries id, name, type, Owner_Lab,
        Visibility, Track_Status and error (Requirements 3.6, 13.19).
        """
        member = identity.require_member()
        conn = db.connect(Path(current_app.config['DATA_ROOT']) / 'genome.db')
        try:
            track = _load_track(conn, track_id)
            if track is None or not _may_read_metadata(member, track, conn):
                return jsonify({'error': 'Track not found'}), 404
            return jsonify(_track_metadata(track))
        finally:
            conn.close()

    @app.route('/api/tracks/<track_id>', methods=['PATCH'])
    def update_track(track_id):
        """
        Change a track's experiment and where it comes from, any of
        ``{"experiment": "Heat stress RNA-seq", "citation": "Stroud et al. (2013)
        Cell", "doi": "10.1016/j.cell.2012.10.054", "geo": "GSE39901"}``;
        ``null``/blank clears one. A DOI may be given as its doi.org address; a
        malformed DOI or GEO accession is refused (400) and nothing changes. The
        owner lab's members change them (a suite track's, a lab admin of any
        lab); anyone else who sees the track gets 403, and someone who does not, 404.
        """
        member = identity.require_member()
        body = request.get_json(silent=True) or {}
        fields = [f for f in TRACK_FIELDS if f in body]
        if not fields and 'signal' not in body:
            return jsonify({'error': 'Nothing to change: send experiment, citation, doi, geo or signal.'}), 400
        try:
            values = {f: TRACK_FIELDS[f](body.get(f)) for f in fields}
        except ValueError as exc:
            return jsonify({'error': str(exc)}), 400
        if 'signal' in body:
            # What a coverage track's values are: how the analyses measure it (signal_kind.py).
            if body['signal'] not in signal_kind.KINDS:
                return jsonify({'error': 'signal is coverage or methylation.'}), 400
            fields += ['signal', 'signal_set_by']
            values.update({'signal': body['signal'], 'signal_set_by': 'member'})
        conn = db.connect(Path(current_app.config['DATA_ROOT']) / 'genome.db')
        try:
            track = conn.execute('SELECT * FROM tracks WHERE id = ?', (track_id,)).fetchone()
            if track is None or not (access.can_view_track(member, track, conn)
                                     or access.is_owner_lab_member(member, track['owner_lab'])):
                return jsonify({'error': 'Track not found'}), 404
            if not access.may_change(member, track['owner_lab']):
                return jsonify({'error': "Only the track's own lab changes its details."}), 403
            if 'signal' in values and track['type'] != 'bigwig':
                return jsonify({'error': 'Only a coverage track has a kind of signal.'}), 400
            conn.execute('UPDATE tracks SET ' + ', '.join(f'{f} = ?' for f in fields) + ' WHERE id = ?',
                         [values[f] for f in fields] + [track_id])
            conn.commit()
            track = conn.execute('SELECT * FROM tracks WHERE id = ?', (track_id,)).fetchone()
        finally:
            conn.close()
        return jsonify(_track_metadata(track))

    @app.route('/api/tracks/<track_id>', methods=['DELETE'])
    def remove_track(track_id):
        """
        Remove a track for good: its row (and with it its shares and conversion
        jobs), its plasmid and Seed Bank tags, and its files. The owner lab's
        members (a suite track's, a lab admin of any lab) remove it, whatever its status; anyone else
        who sees it gets 403, and someone who does not, 404. Notebook pages that
        link to it keep the link, which then says the track is gone.
        """
        member = identity.require_member()
        data_root = Path(current_app.config['DATA_ROOT'])
        conn = db.connect(data_root / 'genome.db')
        try:
            track = _load_track(conn, track_id)
            if track is None or not _may_read_metadata(member, track, conn):
                return jsonify({'error': 'Track not found'}), 404
            if not access.may_change(member, track['owner_lab']):
                return jsonify({'error': "Only the track's own lab removes it."}), 403
            # A queued conversion's upload goes too; a running one is the worker's to tidy.
            scratch = [r['input_path'] for r in conn.execute(
                "SELECT input_path FROM conversion_jobs WHERE track_id = ? AND state != 'running'", (track_id,))]
            conn.execute("DELETE FROM plasmid_tags WHERE target_type = 'track' AND target_id = ?", (track_id,))
            conn.execute("DELETE FROM seed_stock_tags WHERE target_type = 'track' AND target_id = ?", (track_id,))
            conn.execute('DELETE FROM tracks WHERE id = ?', (track_id,))
            conn.commit()
        finally:
            conn.close()
        remove_track_files(data_root, track_id, track['file_path'], scratch)
        return jsonify({'removed': track_id, 'name': track['name']})

    @app.route('/api/tracks/<track_id>/status', methods=['GET'])
    def track_status(track_id):
        """
        A track's conversion status, plus the recorded error when it failed.

        Returns ``track_status`` — ``'converting'``, ``'ready'`` or
        ``'failed'`` — so a member can poll a conversion they uploaded, and the
        recorded ``error`` when the status is ``'failed'`` (Requirements 13.6,
        13.19). Owner_Lab members may poll a ``converting``/``failed`` track;
        viewers may poll a ``ready`` one. The same 404 as the metadata endpoint
        hides a track a member may not reach.
        """
        member = identity.require_member()
        conn = db.connect(Path(current_app.config['DATA_ROOT']) / 'genome.db')
        try:
            track = _load_track(conn, track_id)
            if track is None or not _may_read_metadata(member, track, conn):
                return jsonify({'error': 'Track not found'}), 404
            body = {'track_status': track['track_status']}
            if track['track_status'] == 'failed':
                body['error'] = track['error']
            check = _chrom_check(track)
            if check:
                body['chrom_check'] = check
            return jsonify(body)
        finally:
            conn.close()

    @app.route('/api/tracks/<track_id>/export', methods=['GET'])
    def export_track(track_id):
        """
        Download a track's stored file, named by the track's name.

        Export is a *view* action, so unlike the metadata/status endpoints it
        gates strictly on ``access.can_view_track`` — the owner-lab metadata
        exception does not apply here. A member who may not view the track is
        denied with an HTTP 403 and no bytes (Requirement 5.3); because
        ``can_view_track`` requires ``track_status='ready'``, a converting or
        failed track is not viewable and its export is denied the same way.

        When viewable, the stored file is streamed back as an attachment named
        ``<track name>.<ext>`` — the BigWig itself for a BigWig track
        (Requirement 5.1) and the uploaded feature file in its original format
        for a Feature_Track (Requirement 5.2). The download name uses the
        track's name, sanitised for use as a filename (Requirement 5.4).
        """
        member = identity.require_member()
        conn = db.connect(Path(current_app.config['DATA_ROOT']) / 'genome.db')
        try:
            track = _load_track(conn, track_id)
            # Absent track reads as a 404; a real but unviewable track is a 403
            # with no bytes (Req 5.3). can_view_track requires status 'ready',
            # so a converting/failed track falls into the 403 branch too.
            if track is None:
                return jsonify({'error': 'Track not found'}), 404
            if not access.can_view_track(member, track, conn):
                return jsonify({
                    'error': 'You are not permitted to export this track.'}), 403

            file_path = track['file_path']
            if not file_path or not Path(file_path).exists():
                # Should not happen for a ready track, but fail clearly rather
                # than streaming a missing file.
                return jsonify({
                    'error': 'The track file is not available for export.'}), 404

            download_name = _export_filename(track['name'], track['type'],
                                             file_path)
            return send_file(
                str(file_path),
                mimetype=_export_mimetype(track['type']),
                as_attachment=True,
                download_name=download_name)
        finally:
            conn.close()

    @app.route('/api/tracks/<track_id>/share', methods=['POST'])
    def share_track(track_id):
        """
        Share a track with specific labs and/or the Owner_Lab's chair group.

        Only a member of the track's Owner_Lab may change its sharing: the
        owner-lab guard (``access.require_owner_lab``) runs first, and a member
        outside the Owner_Lab is rejected 403 with every share row left
        unchanged (Requirement 7.6). The JSON body may name ``labs`` (a list of
        lab ids to share with, ``target_type='lab'``) and/or ``chair_group:
        true`` to share with the Owner_Lab's chair group
        (``target_type='chair_group'``).

        Validation is all-or-nothing and persists nothing on rejection: a named
        lab that does not exist is rejected with an invalid-lab error, leaving
        Visibility unchanged (Requirement 7.8); a chair-group share while the
        Owner_Lab is in no chair group is rejected with an "owner lab is in no
        chair group" error (Requirement 7.9). On success the share rows are
        inserted idempotently (a re-share is a no-op, not an error), the track's
        ``visibility`` summary is recomputed from its current shares, and only
        this track changes (Requirements 7.3, 7.4, 7.5).
        """
        member = identity.require_member()
        conn = db.connect(Path(current_app.config['DATA_ROOT']) / 'genome.db')
        try:
            track = _load_track(conn, track_id)
            if track is None:
                return jsonify({'error': 'Track not found'}), 404

            # Owner-lab guard first: an outsider changes nothing (Req 7.6). The
            # 404-vs-403 split is deliberate — an absent track is 404, a real
            # track the member may not administer is a clear 403.
            try:
                access.require_owner_lab(member, track['owner_lab'])
            except access.PermissionDenied as exc:
                return jsonify({'error': str(exc)}), 403

            body = request.get_json(silent=True) or {}
            labs = _requested_labs(body)
            want_chair_group = bool(body.get('chair_group'))
            if not labs and not want_chair_group:
                return jsonify({
                    'error': 'Name one or more labs and/or the chair group to '
                             'share this track with.'}), 400

            # Validate every lab target before touching any row, so a single
            # invalid lab leaves Visibility unchanged (Req 7.8).
            for lab_id in labs:
                if labs_reader.in_demo(member) and lab_id not in labs_reader.demo_lab_ids():
                    return jsonify({'error': 'The demo shares with the demo labs only.'}), 400
                if not _lab_exists(lab_id):
                    return jsonify({
                        'error': f'The lab "{lab_id}" is invalid: it does not '
                                 f'exist or may not be shared with.'}), 400

            # Validate the chair-group target before touching any row: the
            # Owner_Lab must be in a chair group (Req 7.9).
            chair_group_id = None
            if want_chair_group:
                chair_group_id = labs_reader.chair_group_of(track['owner_lab'])
                if not chair_group_id:
                    return jsonify({
                        'error': 'The owner lab is in no chair group, so the '
                                 'track cannot be shared with a chair group.'}), 400

            # Everything validated: insert idempotently. Changes affect only
            # this track (Req 7.3, 7.4, 7.5).
            for lab_id in labs:
                _insert_share(conn, track_id, 'lab', lab_id, member)
            if chair_group_id:
                _insert_share(conn, track_id, 'chair_group', chair_group_id,
                              member)
            _refresh_visibility(conn, track_id)
            # Whoever the track now reaches must see its genome too.
            granted = sharing.sync_genome_access(conn, track['genome_id'], member)
            conn.commit()

            track = _load_track(conn, track_id)
            body = _track_metadata(track)
            body['genome_shared_with'] = granted
            return jsonify(body)
        finally:
            conn.close()

    @app.route('/api/tracks/<track_id>/share', methods=['DELETE'])
    def unshare_track(track_id):
        """
        Revoke a previously granted share: a named lab or the chair group.

        The same owner-lab guard runs first (Requirement 7.6). The JSON body
        names what to revoke — ``labs`` (a list of lab ids) and/or
        ``chair_group: true`` for the Owner_Lab's chair group. Each matching
        ``track_shares`` row is deleted, so affected members immediately lose
        view while the Owner_Lab keeps it, and the ``visibility`` summary is
        recomputed from the remaining shares. Revoking a share that was never
        granted is a no-op, not an error. Only this track changes (Requirement
        7.7).
        """
        member = identity.require_member()
        conn = db.connect(Path(current_app.config['DATA_ROOT']) / 'genome.db')
        try:
            track = _load_track(conn, track_id)
            if track is None:
                return jsonify({'error': 'Track not found'}), 404

            try:
                access.require_owner_lab(member, track['owner_lab'])
            except access.PermissionDenied as exc:
                return jsonify({'error': str(exc)}), 403

            body = request.get_json(silent=True) or {}
            labs = _requested_labs(body)
            revoke_chair_group = bool(body.get('chair_group'))
            if not labs and not revoke_chair_group:
                return jsonify({
                    'error': 'Name one or more labs and/or the chair group to '
                             'revoke sharing from.'}), 400

            for lab_id in labs:
                _delete_share(conn, track_id, 'lab', lab_id)
            if revoke_chair_group:
                # Revoke every chair-group share on this track; the Owner_Lab's
                # chair group is the only one a track can be shared with, so
                # this clears the chair-group grant regardless of its id.
                conn.execute(
                    'DELETE FROM track_shares '
                    'WHERE track_id = ? AND target_type = ?',
                    (track_id, 'chair_group'))
            _refresh_visibility(conn, track_id)
            # Genome access given only for this track's sake goes with it.
            sharing.sync_genome_access(conn, track['genome_id'], member)
            conn.commit()

            track = _load_track(conn, track_id)
            return jsonify(_track_metadata(track))
        finally:
            conn.close()


# ---------------------------------------------------------------------------
# BigWig direct-add (Requirements 3.3, 3.4, 3.5, 4.1) — persist-nothing on reject
# ---------------------------------------------------------------------------


def _add_bigwig(conn, data_root, genome, member, owner_lab, name, upload):
    """
    The BigWig path: alignment-check, then store a ready track or persist nothing.

    The upload is written to a scratch file first (never stored in its final
    place until it is accepted), its header is read, and it is checked against
    the genome's ``chrom_sizes`` by :func:`align.check_alignment`. On rejection
    the scratch file is removed and no ``tracks`` row is written — the
    persist-nothing contract (Requirements 3.4, 3.5). On acceptance a track id
    is minted, the BigWig is moved into ``tracks/<id>/`` and a ``track_status``
    ``ready`` row is committed (Requirements 3.3, 4.1).
    """
    scratch_dir = data_root / 'scratch' / f'upload-{uuid.uuid4().hex}'
    scratch_dir.mkdir(parents=True, exist_ok=True)
    scratch_path = scratch_dir / _safe_name(upload.filename, default='track.bw')
    try:
        upload.save(str(scratch_path))

        header = readers.read_bigwig_header(str(scratch_path))
        chrom_sizes = _chrom_sizes(conn, genome['id'])

        # Chromosome names first: those that differ from the genome's only in
        # style are renamed; a coverage track with any name the genome does not
        # have under any spelling is refused, as before.
        match = chrom_names.match_names(header.chroms, chrom_sizes)
        result = align.check_alignment(
            chrom_names.rename_header(header, match), chrom_sizes)
        if match.unmatched or not result.accepted:
            # Persist nothing: no row, no stored file. Scratch is cleaned in the
            # finally below, so a rejected upload leaves no trace.
            return _alignment_refusal(
                result, chrom_sizes, match,
                _genomes_that_fit(conn, member, header, genome['id']))

        if match.renames:
            renamed_path = scratch_dir / f'renamed-{scratch_path.name}'
            try:
                chrom_names.rewrite_bigwig(str(scratch_path), str(renamed_path),
                                           match.renames)
            except (RuntimeError, OSError, ValueError) as exc:
                return jsonify({
                    'error': 'Track does not align to the reference genome.',
                    'detail': f'Its chromosome names could not be rewritten '
                              f'to the genome\'s: {exc}.',
                }), 400
            renamed_path.replace(scratch_path)

        report = match.report()
        track_id = uuid.uuid4().hex
        stored_path = _store_file(data_root, track_id, scratch_path)
        _insert_track(conn, track_id, genome['id'], name, 'bigwig', owner_lab,
                      member, track_status='ready', file_path=str(stored_path),
                      chrom_check=report)
        conn.commit()
        return jsonify(_track_body(track_id, name, 'bigwig', owner_lab,
                                   report)), 201
    finally:
        shutil.rmtree(scratch_dir, ignore_errors=True)


def _alignment_refusal(result, chrom_sizes, match, fits=()):
    """
    The 400 for a track that does not align, naming every offender.

    ``result`` is the coordinate check on the header under the genome's names
    (so it holds no name offenders of its own); the name offenders come from
    ``match``. The genome's chromosome names are listed too, so the member can
    see what the file should have used, and ``fits_genomes`` names the member's
    other genomes the file does align to, so it can go to the right one.
    """
    parts = []
    if match.unmatched:
        names = ', '.join(match.unmatched)
        plural = 's' if len(match.unmatched) > 1 else ''
        parts.append(f'Chromosome/contig name{plural} not found in the '
                     f'reference genome under any spelling: {names}.')
    parts.extend(result.messages)
    return jsonify({
        'error': 'Track does not align to the reference genome.',
        'detail': ' '.join(parts),
        'unmatched_chroms': list(match.unmatched),
        'out_of_range': [
            {'chrom': v.chrom, 'coordinate': v.coordinate, 'length': v.length}
            for v in result.out_of_range
        ],
        'genome_chroms': list(chrom_sizes),
        'fits_genomes': list(fits),
    }), 400


def _genomes_that_fit(conn, member, header, exclude_id, limit=5):
    """
    The member's other genomes a track's header aligns to, as ``{id, name}``.

    A genome fits when every chromosome the track names is in it under some
    spelling and every coordinate lies within its chromosome — the same test
    the upload itself applies, so offering one means its upload would succeed.
    """
    if header.reason or not header.chroms:
        return []
    out = []
    rows = conn.execute(
        'SELECT id, name, assembly_id, owner_lab, genome_visibility '
        'FROM reference_genomes WHERE id != ? ORDER BY name COLLATE NOCASE',
        (exclude_id,)).fetchall()
    for row in rows:
        if not access.can_view_genome(member, row, conn):
            continue
        sizes = _chrom_sizes(conn, row['id'])
        match = chrom_names.match_names(header.chroms, sizes)
        if match.unmatched:
            continue
        if align.check_alignment(chrom_names.rename_header(header, match),
                                 sizes).accepted:
            out.append({'id': row['id'], 'name': row['name'],
                        'assembly_id': row['assembly_id']})
            if len(out) >= limit:
                break
    return out


# ---------------------------------------------------------------------------
# BED / GFF / GFF3 direct store (Requirement 4.2)
# ---------------------------------------------------------------------------


def _add_feature_track(conn, data_root, genome, member, owner_lab, name, fmt,
                       upload):
    """
    The Feature_Track path: check the chromosome names, then store, ready.

    A gzipped file is unpacked first (the region reader reads plain text). The
    file's chromosome names are checked against the genome's:

    * a name that differs from the genome's only in style (``1`` / ``chr1`` /
      ``Chr1``, ``Mt`` / ``ChrM``) is **renamed** in the stored copy;
    * a file in which **no** name is in the genome is refused, persisting
      nothing — it was made for another assembly;
    * a file in which **some** names are not in the genome is accepted, and the
      response says which, since those features will never be drawn — unless
      another of the member's genomes has all of them, when it is refused and
      that genome offered (``fits_genomes``), since it belongs there;
    * a feature past the end of its (matched) chromosome is refused, persisting
      nothing — the coordinates are from another assembly.

    What was renamed or left unmatched is returned as ``chrom_check`` and kept
    on the track. The stored ``type`` is ``'bed'`` or ``'gff'`` and the row is
    created ``ready`` with its ``file_path`` set (Requirement 4.2).
    """
    scratch_dir = data_root / 'scratch' / f'upload-{uuid.uuid4().hex}'
    scratch_dir.mkdir(parents=True, exist_ok=True)
    scratch_path = scratch_dir / _safe_name(_plain_name(upload.filename),
                                            default='track')
    try:
        upload.save(str(scratch_path))
        if _is_gzip(scratch_path):
            try:
                _gunzip_in_place(scratch_path)
            except (OSError, EOFError) as exc:
                return jsonify({'error': f'The file could not be unpacked: '
                                         f'{exc}.'}), 400
        if fmt == 'bedpe' and scratch_path.stat().st_size > MAX_LINKS_BYTES:
            # The browser reads a links file whole: synteny is small; Hi-C contacts are not for here.
            return jsonify({'error': f'A links (BEDPE) file can be at most {MAX_LINKS_BYTES // 1_000_000} MB '
                                     '(unpacked). Keep the strongest links, or bin them, and upload that.'}), 413

        chrom_sizes = _chrom_sizes(conn, genome['id'])
        header = readers.read_track_header(fmt, str(scratch_path))
        match = chrom_names.match_names(header.chroms, chrom_sizes)
        if match.all_unmatched:
            return jsonify({
                'error': 'Track does not align to the reference genome.',
                'detail': 'None of its chromosome names are in the reference '
                          'genome under any spelling: '
                          + ', '.join(match.unmatched) + '.',
                'unmatched_chroms': match.unmatched,
                'out_of_range': [],
                'genome_chroms': list(chrom_sizes),
                'fits_genomes': _genomes_that_fit(conn, member, header,
                                                  genome['id']),
            }), 400
        result = align.check_alignment(
            chrom_names.rename_header(header, match), chrom_sizes)
        if not result.accepted:
            return _alignment_refusal(
                result, chrom_sizes, match,
                _genomes_that_fit(conn, member, header, genome['id']))
        if match.unmatched:
            # Only part of the file is on this genome. If another of the
            # member's genomes has all of it, the file belongs there instead.
            fits = _genomes_that_fit(conn, member, header, genome['id'])
            if fits:
                return _alignment_refusal(result, chrom_sizes, match, fits)

        if match.renames:
            renamed_path = scratch_dir / f'renamed-{scratch_path.name}'
            chrom_names.rewrite_text_file(scratch_path, renamed_path, fmt,
                                          match.renames)
            renamed_path.replace(scratch_path)

        report = match.report()
        track_id = uuid.uuid4().hex
        stored_path = _store_file(data_root, track_id, scratch_path)
        if fmt != 'bedpe':
            # Links (BEDPE) are read whole, by the viewer and by Circos: no index.
            try:
                # Index it now so the first view is a lookup; if this fails, the
                # first region read builds it instead.
                feature_index.build(stored_path, regions.feature_parser(fmt))
            except (OSError, sqlite3.Error):
                pass
            # And the sorted, compressed copy the viewer reads (serving.py); if the
            # tools are missing, the first view makes it instead.
            serving.prepare_feature_track(stored_path, fmt)
        _insert_track(conn, track_id, genome['id'], name, fmt, owner_lab,
                      member, track_status='ready', file_path=str(stored_path),
                      chrom_check=report)
        conn.commit()
        return jsonify(_track_body(track_id, name, fmt, owner_lab, report)), 201
    finally:
        shutil.rmtree(scratch_dir, ignore_errors=True)


def _plain_name(filename: str) -> str:
    """The upload's filename without a trailing ``.gz``, since it is stored unpacked."""
    name = filename or ''
    return name[:-3] if name.lower().endswith('.gz') else name


def _is_gzip(path: Path) -> bool:
    with open(path, 'rb') as handle:
        return handle.read(2) == b'\x1f\x8b'


def _gunzip_in_place(path: Path) -> None:
    unpacked = path.with_name(path.name + '.unpacked')
    with gzip.open(path, 'rb') as source, open(unpacked, 'wb') as target:
        shutil.copyfileobj(source, target, 1024 * 1024)
    unpacked.replace(path)


# ---------------------------------------------------------------------------
# BAM / wig conversion hook (task 8.1 fills this in)
# ---------------------------------------------------------------------------


def _enqueue_conversion(conn, data_root, genome, member, owner_lab, name, fmt,
                        upload):
    """
    Accept a BAM/wig upload into the durable conversion queue, then return 202.

    These formats are never stored directly: the design routes them through the
    durable conversion queue (``conversion_queue.py``) and the separate
    Conversion_Worker (task 9), which convert them to a BigWig server-side. This
    is the single place that path is entered from the upload endpoint.

    The order here is what makes an oversize upload cost nothing and an accepted
    job durable:

    1. **Stream to scratch under the size ceiling, before any row.** A fresh
       job id is minted and the body is streamed in chunks to
       ``scratch/<job_id>/input.{bam,wig}`` — never read into memory — while
       enforcing ``MAX_BAM_GB``. If the stream exceeds the ceiling the scratch
       directory is removed and the upload is rejected with HTTP 413, creating
       **no** track row and **no** job (Requirement 13.14).
    2. **Only then persist.** Once the original is fully written within the
       ceiling, create the ``converting`` track row (``type`` the final BigWig
       form, ``file_path`` NULL) and commit a ``queued`` ``conversion_jobs`` row
       via :func:`conversion_queue.enqueue` pointing at the scratch input. The job is
       committed before the response is sent, so an accepted conversion survives
       a crash/restart (Requirements 13.1, 13.2, 13.3, 13.20).
    3. **Return 202 immediately**, without waiting for the conversion; the
       worker drives the ``converting`` track to ``ready`` or ``failed``
       (Requirement 13.3).
    """
    max_bam_bytes = int(current_app.config['MAX_BAM_GB']) * _BYTES_PER_GB

    # A job id names the scratch directory from the start, so the committed job
    # row's input_path and the directory the worker cleans always agree.
    job_id = uuid.uuid4().hex
    scratch_dir = data_root / 'scratch' / job_id
    scratch_dir.mkdir(parents=True, exist_ok=True)
    input_path = scratch_dir / f'input.{"bam" if fmt == "bam" else "wig"}'

    # Stream the body to scratch under the ceiling BEFORE creating any row, so
    # an oversize upload leaves no track, no job, and no scratch (Req 13.14).
    oversize = _stream_to_file(upload.stream, input_path, max_bam_bytes)
    if oversize:
        shutil.rmtree(scratch_dir, ignore_errors=True)
        return jsonify({
            'error': 'The uploaded file exceeds the maximum allowed BAM size '
                     f'of {current_app.config["MAX_BAM_GB"]} GB.'}), 413

    # The original is within the ceiling: create the converting track and commit
    # a queued job keyed to it. The converted output is always a BigWig track;
    # type reflects the final stored form (bam/wig -> 'bigwig').
    track_id = uuid.uuid4().hex
    track_type = readers.track_type_for_format(fmt) or 'bigwig'
    _insert_track(conn, track_id, genome['id'], name, track_type, owner_lab,
                  member, track_status='converting', file_path=None)
    conn.commit()
    # Commit the queued job (conversion_queue.enqueue commits) so the accepted
    # conversion is durable before this response returns (Req 13.3, 13.20).
    conversion_queue.enqueue(conn, track_id, fmt, str(input_path))

    body = _track_body(track_id, name, track_type, owner_lab)
    body['track_status'] = 'converting'
    # 202 Accepted: conversion proceeds asynchronously on the worker.
    return jsonify(body), 202


def _stream_to_file(stream, dest, max_bytes: int) -> bool:
    """
    Copy ``stream`` into ``dest`` in chunks, stopping if it exceeds ``max_bytes``.

    Mirrors ``genomes.py``'s streamer: returns True when the stream exceeds the
    ceiling (the partial file is left for the caller to clean up with its
    scratch directory), False when it was written within the limit. Chunked so a
    tens-of-gigabytes BAM is never held in memory at once (Requirement 13.14).
    """
    written = 0
    chunk_size = 1024 * 1024
    with open(dest, 'wb') as handle:
        while True:
            chunk = stream.read(chunk_size)
            if not chunk:
                return False
            written += len(chunk)
            if written > max_bytes:
                return True
            handle.write(chunk)


# ---------------------------------------------------------------------------
# Storage + persistence helpers
# ---------------------------------------------------------------------------


def _store_file(data_root: Path, track_id: str, source: Path) -> Path:
    """
    Move an accepted upload into its permanent ``tracks/<id>/`` home.

    Returns the stored file path, which goes into ``tracks.file_path``. The
    per-track directory keeps each track's data isolated, matching the design's
    on-disk layout (``/genome/tracks/<id>/``).
    """
    track_dir = data_root / 'tracks' / track_id
    track_dir.mkdir(parents=True, exist_ok=True)
    stored_path = track_dir / source.name
    shutil.move(str(source), str(stored_path))
    return stored_path


def _insert_track(conn, track_id, genome_id, name, track_type, owner_lab,
                  created_by, track_status, file_path, chrom_check=None):
    """
    Write one ``tracks`` row.

    ``visibility`` is always ``'lab_only'`` on create (Requirement 4.3);
    ``track_status`` and ``file_path`` vary by path (``ready`` with a path for
    the direct-store formats, ``converting`` with no path for the conversion
    inputs). ``chrom_check`` is what the chromosome-name check renamed or left
    unmatched (``chrom_names.NameMatch.report``), kept as JSON.
    """
    # The experiment and source, when the upload names them: every format's path
    # ends here. A malformed DOI or GEO accession was refused before the file was
    # read (upload_track), so one that fails here is simply not kept.
    try:
        source = upload_source(request.form) if has_request_context() else {}
    except ValueError:
        source = {'experiment': clean_experiment(request.form.get('experiment'))}
    conn.execute(
        'INSERT INTO tracks '
        '(id, genome_id, name, type, owner_lab, visibility, track_status, '
        ' file_path, created_by, chrom_check, experiment, citation, doi, geo) '
        'VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)',
        (track_id, genome_id, name, track_type, owner_lab,
         _initial_visibility(owner_lab),
         track_status, file_path, created_by,
         json.dumps(chrom_check) if chrom_check else None,
         source.get('experiment'), source.get('citation'), source.get('doi'), source.get('geo')))


EXPERIMENT_MAX = 120


def _inside(root: Path, path: Path) -> bool:
    try:
        path.resolve().relative_to(root.resolve())
        return True
    except (ValueError, OSError):
        return False


def remove_track_files(data_root, track_id: str, file_path=None, scratch=()) -> None:
    """
    A removed track's files: its folder (the stored file, a converted BigWig and
    a feature index beside it), its stored file and index if kept elsewhere, and
    the scratch folders of conversions that never ran. Only ever under the data
    root; anything already gone is skipped.
    """
    root = Path(data_root)
    folder = root / 'tracks' / str(track_id)
    if _inside(root / 'tracks', folder) and folder.name == str(track_id):
        shutil.rmtree(folder, ignore_errors=True)
    if file_path:
        for path in (Path(file_path), Path(str(file_path) + '.idx.sqlite')):
            if _inside(root, path) and path.is_file():
                path.unlink(missing_ok=True)
    for item in scratch or ():
        parent = Path(item).parent
        if _inside(root / 'scratch', parent) and parent != root / 'scratch':
            shutil.rmtree(parent, ignore_errors=True)


def clean_experiment(text):
    """An experiment name as kept: trimmed, single-spaced, at most 120 characters; None when blank."""
    text = re.sub(r'\s+', ' ', str(text or '')).strip()[:EXPERIMENT_MAX]
    return text or None


def clean_citation(text):
    """A paper as cited, kept like an experiment name but up to 400 characters."""
    text = re.sub(r'\s+', ' ', str(text or '')).strip()[:400]
    return text or None


_DOI = re.compile(r'^10\.\d{4,9}/\S{1,200}$')


def clean_doi(text):
    """
    A DOI as kept: ``10.1016/j.cell.2012.10.054``, from that or its address
    (https://doi.org/..., doi:...). None when blank; ValueError when it is not one.
    """
    text = str(text or '').strip()
    text = re.sub(r'^(https?://(dx\.)?doi\.org/|doi:\s*)', '', text, flags=re.I).strip()
    if not text:
        return None
    if not _DOI.match(text):
        raise ValueError(f'"{text[:60]}" is not a DOI: one looks like 10.1016/j.cell.2012.10.054.')
    return text


_GEO = re.compile(r'^(GSE|GSM|GPL|GDS)\d{1,9}$')


def clean_geo(text):
    """
    GEO accessions as kept: upper-case, space-separated, each once, in the order
    given (series GSE, samples GSM, platforms GPL, datasets GDS). None when
    blank; ValueError naming the first one that is not an accession.
    """
    found = []
    for word in re.split(r'[\s,;]+', str(text or '').upper()):
        if not word:
            continue
        if not _GEO.match(word):
            raise ValueError(f'"{word[:30]}" is not a GEO accession: they look like GSE39901 or GSM980986.')
        if word not in found:
            found.append(word)
    if len(found) > 50:
        raise ValueError('At most 50 GEO accessions per track.')
    return ' '.join(found) or None


# What PATCH /api/tracks/<id> and an upload may set, and how each is cleaned.
# Marking a sequence reads the whole reference for every sequence asked for, so the work grows with
# both. Measured on Arabidopsis (121 Mb): about 2.4 s per sequence, i.e. ~20 s per sequence per Gb.
# Anything past INLINE_MOTIF_SECONDS goes to the worker's queue instead of holding the request open,
# which a proxy would cut off long before a big genome finished.
SECONDS_PER_SEQUENCE_PER_GB = 20.0
INLINE_MOTIF_SECONDS = 45


class MotifNotFound(Exception):
    """No hit anywhere on the genome: no track is made, rather than an empty one left behind."""


def motif_seconds(queries, chroms) -> float:
    """Roughly how long searching the whole reference for these sequences will take."""
    return SECONDS_PER_SEQUENCE_PER_GB * len(queries) * (sum(chroms.values()) / 1e9)


def motif_wait_message(queries, chroms, estimate: float) -> str:
    """Why it is not answering at once, in the member's terms."""
    about = f'{round(estimate / 60)} minutes' if estimate >= 90 else f'{round(estimate)} seconds'
    bp = sum(chroms.values())
    size = f'{bp / 1e9:.1f} Gb' if bp >= 1e9 else f'{round(bp / 1e6)} Mb'
    return (f'{len(queries)} sequences on a {size} genome takes about {about}: '
            'every sequence is looked for along the whole reference, on both strands. '
            'It is running in the background, and the track will appear when it is done. '
            'You can close this and keep browsing.')


def build_motif_track(conn, data_root: Path, genome, owner_lab: str, member: str, name: str,
                      source: dict, queries, chroms, fasta) -> dict:
    """Search the reference and keep what was found as a BED track. Used directly and from the queue."""
    hits, capped = motifs.search(fasta, queries, chroms)
    if not hits:
        raise MotifNotFound('Not found on this genome, on either strand. Check the sequence, and that '
                            'it is from this assembly.')
    hits = motifs.number_hits(hits)
    track_id = uuid.uuid4().hex
    scratch_dir = data_root / 'scratch' / f'motif-{track_id}'
    scratch_dir.mkdir(parents=True, exist_ok=True)
    try:
        bed_path = scratch_dir / f'{_safe_name(name, default="sequence")}.bed'
        bed_path.write_text(motifs.bed_text(hits), encoding='utf-8', newline='')
        stored_path = _store_file(data_root, track_id, bed_path)
    finally:
        shutil.rmtree(scratch_dir, ignore_errors=True)
    try:
        feature_index.build(stored_path, regions.feature_parser('bed'))
    except (OSError, sqlite3.Error):
        pass                       # the first view builds it instead
    serving.prepare_feature_track(stored_path, 'bed')
    conn.execute(
        'INSERT INTO tracks (id, genome_id, name, type, owner_lab, visibility, track_status, '
        ' file_path, created_by, experiment, citation, doi, geo) '
        "VALUES (?, ?, ?, 'bed', ?, ?, 'ready', ?, ?, ?, ?, ?, ?)",
        (track_id, genome['id'], name, owner_lab, _initial_visibility(owner_lab),
         str(stored_path), member, source.get('experiment'), source.get('citation'),
         source.get('doi'), source.get('geo')))
    conn.commit()
    per_sequence = {}
    for hit in hits:
        key = hit.name.rsplit('.', 1)[0] if '.' in hit.name else hit.name
        per_sequence[key] = per_sequence.get(key, 0) + 1
    return {**_track_body(track_id, name, 'bed', owner_lab),
            'found': len(hits), 'per_sequence': per_sequence, 'capped': capped,
            'searched': [q.name for q in queries]}


def add_bed_track(conn, data_root: Path, genome_id: str, owner_lab: str, member: str, name: str,
                  text: str) -> dict:
    """A BED track of the member's lab made from text the suite wrote (a heatmap's cluster)."""
    track_id = uuid.uuid4().hex
    scratch_dir = data_root / 'scratch' / f'bed-{track_id}'
    scratch_dir.mkdir(parents=True, exist_ok=True)
    try:
        bed_path = scratch_dir / f'{_safe_name(name, default="features")}.bed'
        bed_path.write_text(text, encoding='utf-8', newline='')
        stored_path = _store_file(data_root, track_id, bed_path)
    finally:
        shutil.rmtree(scratch_dir, ignore_errors=True)
    try:
        feature_index.build(stored_path, regions.feature_parser('bed'))
    except (OSError, sqlite3.Error):
        pass                       # the first view builds it instead
    serving.prepare_feature_track(stored_path, 'bed')
    conn.execute(
        'INSERT INTO tracks (id, genome_id, name, type, owner_lab, visibility, track_status, file_path, created_by) '
        "VALUES (?, ?, ?, 'bed', ?, ?, 'ready', ?, ?)",
        (track_id, genome_id, name, owner_lab, _initial_visibility(owner_lab), str(stored_path), member))
    conn.commit()
    return {**_track_body(track_id, name, 'bed', owner_lab), 'features': text.count('\n')}


def run_motif_job(conn, data_root: Path, job, params: dict) -> dict:
    """The queued form of the above: the worker calls this through analysis.run_job."""
    genome = conn.execute('SELECT * FROM reference_genomes WHERE id = ?', (job['genome_id'],)).fetchone()
    if genome is None:
        raise MotifNotFound('The genome has gone.')
    name = (params.get('name') or '').strip() or 'sequence'
    queries = motifs.parse_queries(str(params.get('sequences') or ''), name)
    chroms = _chrom_sizes(conn, genome['id'])
    fasta = serving.reference_path(data_root, genome['id'])
    if not fasta.exists():
        raise MotifNotFound("This genome's sequence is not ready yet.")
    source = {f: params.get(f) for f in TRACK_FIELDS}
    return build_motif_track(conn, data_root, genome, params.get('owner_lab'), job['member'],
                             name, source, queries, chroms, fasta)


TRACK_FIELDS = {'experiment': clean_experiment, 'citation': clean_citation,
                'doi': clean_doi, 'geo': clean_geo}


def upload_source(form) -> dict:
    """The experiment and source an upload's form names, cleaned (ValueError when malformed)."""
    return {f: clean(form.get(f)) for f, clean in TRACK_FIELDS.items()}


def _track_body(track_id, name, track_type, owner_lab, chrom_check=None):
    """The JSON a successful create returns, matching the read endpoints' shape."""
    body = {
        'id': track_id,
        'name': name,
        'type': track_type,
        'owner_lab': owner_lab,
        'visibility': _initial_visibility(owner_lab),
    }
    if chrom_check:
        body['chrom_check'] = chrom_check
    return body


def _track_owner(member: str, genome, suite_track):
    """
    The lab a new track on ``genome`` belongs to, as ``(owner_lab, refusal)``.

    Normally the member's current lab (None when they are in no lab). Asked for
    a suite track (``suite_track`` truthy), it is the suite's own: allowed only
    on a suite reference genome and only to a lab admin of some lab, refused
    otherwise with a response to return.
    """
    if str(suite_track or '').strip().lower() not in ('1', 'true', 'yes', 'on'):
        return labs_reader.current_lab(member), None
    if genome['owner_lab'] != access.SUITE_OWNER:
        return None, (jsonify({'error': 'Only a track on a suite reference genome '
                                        'can be shared with everyone in the suite.'}), 400)
    if not access.may_manage_suite(member):
        return None, (jsonify({'error': 'Only a lab admin can add a suite track.'}), 403)
    return access.SUITE_OWNER, None


def _initial_visibility(owner_lab: str) -> str:
    """``lab_only`` for a lab's track (Req 4.3); ``suite`` for the suite's own."""
    if owner_lab == access.SUITE_OWNER:
        return access.SUITE_VISIBILITY
    return 'lab_only'


def _chrom_check(track):
    """A track row's stored chromosome-name report, or None."""
    try:
        raw = track['chrom_check']
    except (IndexError, KeyError):
        return None
    if not raw:
        return None
    try:
        return json.loads(raw)
    except ValueError:
        return None


def _chrom_sizes(conn, genome_id: str):
    """The genome's ``chrom -> length_bp`` map, for the alignment check."""
    rows = conn.execute(
        'SELECT chrom, length_bp FROM chrom_sizes WHERE genome_id = ?',
        (genome_id,)).fetchall()
    return {row['chrom']: int(row['length_bp']) for row in rows}


def _load_genome(conn: sqlite3.Connection, genome_id: str):
    """The reference_genomes row for this id, or None when there is none."""
    return conn.execute(
        'SELECT id, name, assembly_id, owner_lab, genome_visibility '
        'FROM reference_genomes WHERE id = ?', (genome_id,)).fetchone()


# ---------------------------------------------------------------------------
# Track metadata / status / sharing helpers (Requirements 3.6, 7, 13.6, 13.19)
# ---------------------------------------------------------------------------


def _load_track(conn: sqlite3.Connection, track_id: str):
    """The tracks row for this id, or None when there is none."""
    return conn.execute('SELECT * FROM tracks WHERE id = ?', (track_id,)).fetchone()


def _may_read_metadata(member: str, track, conn) -> bool:
    """
    Whether this member may read a track's metadata/status.

    A member may read it when they could view the track
    (``access.can_view_track`` — which requires ``track_status='ready'``) OR
    when they belong to the Owner_Lab. The Owner_Lab branch is what lets the
    owning lab watch its own ``converting``/``failed`` track and read the
    recorded error, even though such a track is viewable by no one
    (Requirement 13.19).
    """
    if access.can_view_track(member, track, conn):
        return True
    return access.is_owner_lab_member(member, track['owner_lab'])


def _track_metadata(track) -> dict:
    """
    The metadata body for a track (Requirements 3.6, 13.19).

    Carries id, name, type, Owner_Lab, Visibility, Track_Status and the
    recorded error (``None`` unless the status is ``failed``).
    """
    return {
        'id': track['id'],
        'genome_id': track['genome_id'] if 'genome_id' in track.keys() else None,
        'name': track['name'],
        'type': track['type'],
        'owner_lab': track['owner_lab'],
        'visibility': track['visibility'],
        'track_status': track['track_status'],
        'error': track['error'],
        'chrom_check': _chrom_check(track),
        'experiment': track['experiment'] if 'experiment' in track.keys() else None,
        'citation': track['citation'] if 'citation' in track.keys() else None,
        'doi': track['doi'] if 'doi' in track.keys() else None,
        'geo': track['geo'] if 'geo' in track.keys() else None,
        'signal': track['signal'] if 'signal' in track.keys() else None,
        'created_at': track['created_at'] if 'created_at' in track.keys() else None,
    }


def _requested_labs(body: dict):
    """
    The lab ids named in a share/unshare body, de-duplicated and non-empty.

    Accepts ``labs`` as a list of ids (or a single id string for convenience);
    blank entries are dropped. Order is preserved so an invalid lab is reported
    predictably.
    """
    raw = body.get('labs', [])
    if isinstance(raw, str):
        raw = [raw]
    seen = []
    for lab_id in raw:
        lab_id = (lab_id or '').strip() if isinstance(lab_id, str) else ''
        if lab_id and lab_id not in seen:
            seen.append(lab_id)
    return seen


def _lab_exists(lab_id: str) -> bool:
    """
    Whether a lab with this id exists in ``suite.db`` (read-only), through
    ``labs_reader`` like every other lab lookup here. An absent or unreadable
    store reads as "no such lab" (Requirement 7.8).
    """
    return bool(lab_id) and labs_reader.lab_name(lab_id) is not None


def _insert_share(conn, track_id, target_type, target_id, granted_by):
    """
    Add one ``track_shares`` row idempotently.

    ``INSERT OR IGNORE`` against the ``(track_id, target_type, target_id)``
    primary key makes a re-share a no-op rather than an error, so sharing with a
    lab that already has access succeeds quietly.
    """
    conn.execute(
        'INSERT OR IGNORE INTO track_shares '
        '(track_id, target_type, target_id, granted_by) VALUES (?, ?, ?, ?)',
        (track_id, target_type, target_id, granted_by))


def _delete_share(conn, track_id, target_type, target_id):
    """Remove one ``track_shares`` row; a no-op when the share was never granted."""
    conn.execute(
        'DELETE FROM track_shares '
        'WHERE track_id = ? AND target_type = ? AND target_id = ?',
        (track_id, target_type, target_id))


def _refresh_visibility(conn, track_id) -> None:
    """
    Recompute a track's ``visibility`` summary from its current shares.

    The summary mirrors what the track is shared with: ``'chair_group'`` when a
    chair-group share exists, ``'labs'`` when one or more specific labs are
    shared with, otherwise back to the ``'lab_only'`` default. A chair-group
    share takes precedence in the summary because it is the broader grant; both
    kinds of share rows are kept regardless, so the summary is a label, not the
    source of truth (``track_shares`` is). Kept narrow to this track id so no
    other track changes (Requirements 7.3, 7.4, 7.5, 7.7).
    """
    rows = conn.execute(
        'SELECT DISTINCT target_type FROM track_shares WHERE track_id = ?',
        (track_id,)).fetchall()
    types = {r['target_type'] for r in rows}
    if 'chair_group' in types:
        visibility = 'chair_group'
    elif 'lab' in types:
        visibility = 'labs'
    else:
        visibility = 'lab_only'
    conn.execute('UPDATE tracks SET visibility = ? WHERE id = ?',
                 (visibility, track_id))


def _safe_name(filename: str, default: str) -> str:
    """
    A safe basename for an uploaded file, stripping any path components.

    Only the final name component is kept (werkzeug already discards most path
    parts, but strip defensively), so a crafted filename cannot escape the
    scratch/track directory.
    """
    base = Path((filename or '').replace('\\', '/')).name.strip()
    return base or default


# ---------------------------------------------------------------------------
# Export naming + content type (Requirements 5.1, 5.2, 5.4)
# ---------------------------------------------------------------------------

# The extension each stored track type carries when exported. A BigWig track is
# a ``.bw``; a feature track keeps the format it was uploaded in, so its
# extension is taken from the stored file rather than a fixed value here.
_EXPORT_EXTENSIONS = {'bigwig': '.bw'}

# Content types by stored track type; feature formats have no single registered
# type, so the octet-stream default below is used for them.
_EXPORT_MIMETYPES = {'bigwig': 'application/octet-stream'}
# A links (BEDPE) track: synteny blocks and the like, read whole by the viewer and by Circos.
MAX_LINKS_BYTES = 100_000_000


def _export_filename(track_name: str, track_type: str, file_path: str) -> str:
    """
    The download filename for an exported track: the track name + extension.

    The base name is the track's own name sanitised for a filesystem/header
    (Requirement 5.4); the extension reflects the track's type — ``.bw`` for a
    BigWig track, and for a feature track the extension of the stored uploaded
    file so it comes back in its original format (``.bed``/``.gff3``/...,
    Requirement 5.2).
    """
    base = _safe_filename_base(track_name) or 'track'
    ext = _EXPORT_EXTENSIONS.get(track_type)
    if ext is None:
        # Feature tracks keep their uploaded extension (bed/gff/gff3/...).
        ext = Path(file_path).suffix or ''
    return f'{base}{ext}'


def _export_mimetype(track_type: str) -> str:
    """The content type for an exported track; octet-stream for feature files."""
    return _EXPORT_MIMETYPES.get(track_type, 'application/octet-stream')


def _safe_filename_base(name: str) -> str:
    """
    A filename-safe base derived from a track name (no extension).

    Path separators and characters awkward in a filename or a
    ``Content-Disposition`` header are replaced with underscores, surrounding
    whitespace/dots are trimmed, and the result is length-capped so a long
    track name cannot produce an unwieldy header. An empty result is left for
    the caller to default.
    """
    cleaned = re.sub(r'[\\/:*?"<>|\r\n\t]+', '_', (name or '').strip())
    cleaned = cleaned.strip(' .')
    return cleaned[:150]
