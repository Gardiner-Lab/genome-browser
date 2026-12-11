"""
Suite reference genomes and suite tracks, and what the suite administrator may do.

A suite reference genome belongs to the whole suite, not a lab, and every
signed-in member sees it. A lab admin (of any lab) adds one, and adds suite
tracks to it by asking for them; their other tracks stay their lab's.

The suite administrator manages accounts and labs in the portal and gets no
extra rights in this module: in no lab they are an ordinary member without a
lab, and in a lab they have exactly the rights of their role there. The
account directory (moclo.db) marks 'admin' and 'admin_a' as administrators to
prove the flag is ignored.
"""

import io
import sqlite3

import pytest

import app as app_module
import labs_reader
import tags

FASTA = b'>Chr1\nACGTACGTAC\n>ChrM\nACGT\n'
GFF = b'Chr1\t.\tgene\t1\t8\t.\t+\t.\tID=g1\n'

# username -> [(lab_id, role)]
LABS = {
    'alice': [('labA', 'member')],
    'boss': [('labA', 'lab_admin')],
    'bob': [('labB', 'member')],
    'boss_b': [('labB', 'lab_admin')],
    'lead_b': [('labB', 'lab_lead')],
    'admin_a': [('labA', 'member')],      # an administrator who is a plain member of lab A
    'demo_boss': [('labDemo', 'lab_admin')],
    # 'admin': an administrator in no lab
}


@pytest.fixture
def suite(tmp_path, monkeypatch):
    data_root = tmp_path / 'genome-data'

    # The account directory says 'admin' and 'admin_a' are suite administrators.
    moclo = tmp_path / 'moclo.db'
    conn = sqlite3.connect(moclo)
    conn.execute('CREATE TABLE users (username TEXT PRIMARY KEY, is_admin INTEGER)')
    conn.executemany('INSERT INTO users VALUES (?, ?)',
                     [('admin', 1), ('admin_a', 1)] + [(u, 0) for u in LABS if u != 'admin_a'])
    conn.commit()
    conn.close()
    monkeypatch.setenv('MOCLO_DB', str(moclo))

    class Config(app_module.Config):
        DATA_ROOT = data_root

    application = app_module.create_app(Config())
    application.config['TESTING'] = True

    monkeypatch.setattr(
        labs_reader, 'labs_of',
        lambda u: [{'lab_id': lab, 'lab': lab, 'role': role} for lab, role in LABS.get(u, [])])
    monkeypatch.setattr(labs_reader, 'chair_group_of', lambda lab: None)
    monkeypatch.setattr(labs_reader, 'labs_in_chair_group', lambda g: [])
    monkeypatch.setattr(labs_reader, 'demo_lab_ids', lambda: {'labDemo'})
    client = application.test_client()

    def as_user(user):
        return {'X-Suite-User': user}

    def add_genome(user, suite_reference='true', assembly='TAIR10'):
        return client.post('/api/genomes', data={
            'name': 'Arabidopsis thaliana (TAIR10 / Araport11)',
            'assembly_id': assembly,
            'suite_reference': suite_reference,
            'file': (io.BytesIO(FASTA), 'TAIR10_chr_all.fas'),
        }, headers=as_user(user), content_type='multipart/form-data')

    def add_track(user, genome_id, suite_track=None, body=GFF):
        data = {'name': 'Araport11 genes', 'file': (io.BytesIO(body), 'genes.gff3')}
        if suite_track is not None:
            data['suite_track'] = suite_track
        return client.post(f'/api/genomes/{genome_id}/tracks', data=data,
                           headers=as_user(user), content_type='multipart/form-data')

    return {'client': client, 'as': as_user, 'add_genome': add_genome,
            'add_track': add_track}


def _ids(resp):
    return [x['id'] for x in resp.get_json()]


# ---------------------------------------------------------------------------
# Suite reference genomes: a lab admin's
# ---------------------------------------------------------------------------

def test_a_lab_admin_adds_a_suite_reference_every_member_sees(suite):
    resp = suite['add_genome']('boss')
    assert resp.status_code == 201, resp.get_json()
    body = resp.get_json()
    assert body['owner_lab'] == 'suite'
    assert body['genome_visibility'] == 'suite'

    for user in ('alice', 'bob', 'boss', 'admin', 'admin_a', 'demo_boss'):
        listed = suite['client'].get('/api/genomes', headers=suite['as'](user))
        assert _ids(listed) == [body['id']], user
        detail = suite['client'].get(f"/api/genomes/{body['id']}", headers=suite['as'](user))
        assert detail.status_code == 200, user


@pytest.mark.parametrize('user', ['admin', 'admin_a', 'alice', 'lead_b', 'demo_boss'])
def test_only_a_lab_admin_adds_a_suite_reference(suite, user):
    resp = suite['add_genome'](user)
    assert resp.status_code == 403, user
    assert 'lab admin' in resp.get_json()['error']
    assert suite['client'].get('/api/genomes', headers=suite['as']('bob')).get_json() == []


def test_without_the_flag_an_upload_is_still_the_lab_s(suite):
    resp = suite['add_genome']('boss', suite_reference='')
    assert resp.status_code == 201
    assert resp.get_json()['owner_lab'] == 'labA'
    assert suite['client'].get('/api/genomes', headers=suite['as']('bob')).get_json() == []


def test_an_administrator_in_no_lab_cannot_add_a_lab_genome_either(suite):
    resp = suite['add_genome']('admin', suite_reference='')
    assert resp.status_code == 400


@pytest.mark.parametrize('user, expected', [
    ('boss', True), ('boss_b', True), ('admin', False), ('admin_a', False),
    ('alice', False), ('lead_b', False), ('demo_boss', False)])
def test_the_page_is_told_who_may_add_suite_references(suite, user, expected):
    resp = suite['client'].get('/api/me', headers=suite['as'](user))
    assert resp.get_json() == {'suite_references': expected}


# ---------------------------------------------------------------------------
# Suite tracks
# ---------------------------------------------------------------------------

def test_a_lab_admin_s_suite_track_is_seen_by_every_member(suite):
    genome_id = suite['add_genome']('boss').get_json()['id']
    resp = suite['add_track']('boss', genome_id, suite_track='true')
    assert resp.status_code == 201, resp.get_json()
    track = resp.get_json()
    assert track['owner_lab'] == 'suite'
    assert track['visibility'] == 'suite'
    for user in ('alice', 'bob', 'admin'):
        library = suite['client'].get(f'/api/genomes/{genome_id}/tracks', headers=suite['as'](user))
        assert _ids(library) == [track['id']], user
        region = suite['client'].get(f"/api/tracks/{track['id']}/region?chrom=Chr1&start=0&end=10",
                                     headers=suite['as'](user))
        assert region.status_code == 200, user


def test_a_lab_admin_s_track_on_a_suite_genome_is_their_lab_s_unless_asked(suite):
    genome_id = suite['add_genome']('boss').get_json()['id']
    resp = suite['add_track']('boss', genome_id)
    assert resp.status_code == 201
    assert resp.get_json()['owner_lab'] == 'labA'
    assert resp.get_json()['visibility'] == 'lab_only'
    assert suite['client'].get(f'/api/genomes/{genome_id}/tracks',
                               headers=suite['as']('bob')).get_json() == []


def test_a_member_s_track_on_a_suite_reference_stays_their_lab_s(suite):
    genome_id = suite['add_genome']('boss').get_json()['id']
    resp = suite['add_track']('alice', genome_id)
    assert resp.status_code == 201
    track = resp.get_json()
    assert track['owner_lab'] == 'labA'
    assert track['visibility'] == 'lab_only'
    assert suite['client'].get(f'/api/genomes/{genome_id}/tracks',
                               headers=suite['as']('bob')).get_json() == []


@pytest.mark.parametrize('user', ['admin', 'admin_a', 'alice'])
def test_only_a_lab_admin_adds_a_suite_track(suite, user):
    genome_id = suite['add_genome']('boss').get_json()['id']
    resp = suite['add_track'](user, genome_id, suite_track='true')
    assert resp.status_code == 403, user
    marked = suite['client'].post(f'/api/genomes/{genome_id}/tracks/from-sequence',
                                  json={'name': 'guides', 'sequences': 'ACGTACGTAC', 'suite_track': True},
                                  headers=suite['as'](user))
    assert marked.status_code == 403, user
    assert suite['client'].get(f'/api/genomes/{genome_id}/tracks',
                               headers=suite['as']('bob')).get_json() == []


def test_a_suite_track_needs_a_suite_genome(suite):
    genome_id = suite['add_genome']('boss', suite_reference='').get_json()['id']
    assert suite['add_track']('boss', genome_id, suite_track='true').status_code == 400


def test_a_suite_track_is_changed_and_removed_by_a_lab_admin_of_any_lab(suite):
    genome_id = suite['add_genome']('boss').get_json()['id']
    track_id = suite['add_track']('boss', genome_id, suite_track='true').get_json()['id']
    client, as_user = suite['client'], suite['as']

    for user in ('admin', 'admin_a', 'alice', 'bob', 'lead_b'):
        assert client.patch(f'/api/tracks/{track_id}', json={'experiment': 'x'},
                            headers=as_user(user)).status_code == 403, user
        assert client.delete(f'/api/tracks/{track_id}', headers=as_user(user)).status_code == 403, user
        listed = client.get(f'/api/genomes/{genome_id}/tracks', headers=as_user(user)).get_json()
        assert listed[0]['can_change'] is False, user

    listed = client.get(f'/api/genomes/{genome_id}/tracks', headers=as_user('boss_b')).get_json()
    assert listed[0]['can_change'] is True
    assert client.patch(f'/api/tracks/{track_id}', json={'experiment': 'Reference'},
                        headers=as_user('boss_b')).status_code == 200
    assert client.delete(f'/api/tracks/{track_id}', headers=as_user('boss_b')).status_code == 200


def test_suite_reference_cannot_be_reshared_by_a_member(suite):
    genome_id = suite['add_genome']('boss').get_json()['id']
    resp = suite['client'].post(f'/api/genomes/{genome_id}/share',
                                json={'chair_group': 'g1'},
                                headers=suite['as']('alice'))
    assert resp.status_code in (400, 403)


# ---------------------------------------------------------------------------
# The suite administrator sees and changes only what any member would
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('admin', ['admin', 'admin_a'])
def test_an_administrator_cannot_see_or_change_another_lab_s_genome_and_tracks(suite, admin):
    client, as_user = suite['client'], suite['as']
    genome_id = suite['add_genome']('bob', suite_reference='', assembly='LabB1').get_json()['id']
    track_id = suite['add_track']('bob', genome_id).get_json()['id']

    assert genome_id not in _ids(client.get('/api/genomes', headers=as_user(admin)))
    for url in (f'/api/genomes/{genome_id}', f'/api/genomes/{genome_id}/tracks',
                f'/api/genomes/{genome_id}/tags', f'/api/genomes/{genome_id}/shares',
                f'/api/tracks/{track_id}', f'/api/tracks/{track_id}/tags',
                f'/api/tracks/{track_id}/shares',
                f'/api/tracks/{track_id}/region?chrom=Chr1&start=0&end=10'):
        assert client.get(url, headers=as_user(admin)).status_code == 404, url
    # Export refuses with 403 and no bytes for anyone who may not view the track.
    assert client.get(f'/api/tracks/{track_id}/export', headers=as_user(admin)).status_code == 403
    found = client.get('/api/tracks?q=Araport', headers=as_user(admin)).get_json()
    assert track_id not in str(found)
    assert client.patch(f'/api/tracks/{track_id}', json={'experiment': 'x'},
                        headers=as_user(admin)).status_code == 404
    assert client.delete(f'/api/tracks/{track_id}', headers=as_user(admin)).status_code == 404
    assert client.post(f'/api/tracks/{track_id}/share', json={'labs': ['labA']},
                       headers=as_user(admin)).status_code in (403, 404)
    assert client.post(f'/api/genomes/{genome_id}/share', json={'chair_groups': ['g1']},
                       headers=as_user(admin)).status_code in (403, 404)
    # Lab B still has its track.
    assert _ids(client.get(f'/api/genomes/{genome_id}/tracks', headers=as_user('bob'))) == [track_id]


def test_an_administrator_in_a_lab_has_their_role_s_rights_there(suite):
    client, as_user = suite['client'], suite['as']
    genome_id = suite['add_genome']('alice', suite_reference='', assembly='LabA1').get_json()['id']
    track_id = suite['add_track']('alice', genome_id).get_json()['id']
    # A member of lab A sees and changes lab A's track, as any member of lab A does.
    assert _ids(client.get(f'/api/genomes/{genome_id}/tracks', headers=as_user('admin_a'))) == [track_id]
    assert client.patch(f'/api/tracks/{track_id}', json={'experiment': 'x'},
                        headers=as_user('admin_a')).status_code == 200
    # Their own upload is lab A's.
    own = suite['add_track']('admin_a', genome_id)
    assert own.status_code == 201
    assert own.get_json()['owner_lab'] == 'labA'


def test_an_administrator_s_seed_bank_view_is_their_own_not_everything(suite):
    assert tags._seed_labs_seen('admin') == {'user:admin'}
    assert tags._seed_labs_seen('admin_a') == {'laba'}


def test_a_lab_admin_marks_a_sequence_as_a_suite_track_only_when_asked(suite):
    genome_id = suite['add_genome']('boss').get_json()['id']
    url = f'/api/genomes/{genome_id}/tracks/from-sequence'
    suite_one = suite['client'].post(url, json={'name': 'guides', 'sequences': 'ACGTACGTAC', 'suite_track': True},
                                     headers=suite['as']('boss'))
    assert suite_one.status_code == 201, suite_one.get_json()
    assert suite_one.get_json()['owner_lab'] == 'suite'
    lab_one = suite['client'].post(url, json={'name': 'mine', 'sequences': 'ACGTACGTAC'},
                                   headers=suite['as']('boss'))
    assert lab_one.status_code == 201, lab_one.get_json()
    assert lab_one.get_json()['owner_lab'] == 'labA'
