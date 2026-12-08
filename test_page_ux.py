"""The page's own behaviour, where it has gone wrong before: read from browser.js, as test_feature_search does."""
import re
from pathlib import Path

import pytest

JS = (Path(__file__).with_name('static') / 'browser.js').read_text(encoding='utf-8')


def body(name):
    """The text of one function in browser.js, up to the next function at the same depth."""
    m = re.search(r'\n    function ' + name + r'\(.*?\n    }\n', JS, re.S)
    assert m, name
    return m.group(0)


def test_opening_the_browser_starts_at_the_top_of_the_page():
    # Opened from the foot of a long track list, the page stayed scrolled below the browser: an empty page.
    assert 'window.scrollTo(0, 0)' in body('openBrowser')
    assert 'window.scrollTo(0, 0)' in body('showChoose')


def test_start_at_takes_a_gene_and_a_sequence_in_any_case():
    resolve = body('resolveLocus')
    assert '/feature-search?name=' in resolve           # a gene's name, as the browser's own search box takes it
    assert 'toLowerCase()' in resolve                   # "chr1" is Chr1
    assert 'resolveLocus(' in body('openFromChoice')


def test_a_second_open_makes_the_first_stale_instead_of_drawing_two_browsers():
    opening = body('openBrowser')
    assert 'var seq = state.openSeq' in opening
    assert opening.count('seq !== state.openSeq') >= 2      # before drawing, and once igv has made its browser
    assert 'igv.removeBrowser(browser)' in opening
    assert 'state.openSeq = (state.openSeq || 0) + 1' in body('closeBrowser')


def test_leaving_the_browser_saves_a_change_still_waiting_to_be_saved():
    closing = body('closeBrowser')
    assert re.search(r'if \(state\.saveTimer\) \{[^}]*saveView\(\);', closing, re.S)
    saving = body('saveView')
    # The ticks are taken at once, not when the server answers, which could be after the list was drawn.
    assert saving.index('state.selected = new Set(enabled)') < saving.index("postJSON(API + '/view'")
    assert 'state.lastOptions' in saving and 'state.lastOptions' in body('openChosen')


@pytest.mark.parametrize('watch, dialog', [('watchAnalysis', 'analyse-dialog'), ('watchMotif', 'motif-dialog')])
def test_a_job_finishing_with_its_dialog_closed_says_so(watch, dialog):
    watching = body(watch)
    assert f"!el('{dialog}').open" in watching and 'jobNotice(' in watching
    assert 'id="job-notice"' in (Path(__file__).with_name('views.py')).read_text(encoding='utf-8')


def test_reopening_a_dialog_while_its_job_runs_does_not_start_a_second():
    assert "el('analyse-run').disabled = !!state.analyseJob" in body('openAnalyseDialog')
    assert "el('motif-go').disabled = !!state.motifJob" in body('openMotifDialog')


def test_the_page_reopens_the_genome_this_tab_had_open():
    # Coming back to /genome/ in the same tab sent people to the choices again; it reopens the genome instead.
    routing = body('route')
    assert 'openInThisTab()' in routing
    assert 'history.state && history.state.choose' in routing     # Forward to the choices still shows them
    assert 'sessionStorage' in body('openInThisTab')              # the tab's own: a new tab starts at the choices
    opening = body('openBrowser')
    assert 'rememberOpen(genome.id)' in opening
    assert opening.count('forgetOpen()') == 2                    # never opened, and could not open
    change = JS[JS.index("el('change').addEventListener"):]
    change = change[:change.index('});')]
    assert 'forgetOpen()' in change and "pushState({ choose: true }" in change
