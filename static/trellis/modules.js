/*
 * The suite's other tools, as a row of icons in the top bar, so every tool reaches every other one.
 *
 * The list is the suite's own (landing/tools.json, served at /tools.json beside the landing page), so a tool
 * added there appears here without each tool being changed. Running on its own, outside the suite, that file
 * is not there and nothing is added.
 *
 * Each has a keyboard shortcut, for a macropad or the keyboard: Ctrl+Shift+1 to Ctrl+Shift+9 open the tools
 * in the order of the bar (the digits on the number pad too), and Ctrl+Shift+0 the suite's own page. On a Mac
 * it is Control (not Command), as Command+digit changes tabs. The shortcuts work wherever the cursor is, even
 * while typing, so they are ones no tool and no browser uses.
 *
 * Include it after the header: <script src="…/static/trellis/modules.js" defer></script>
 */
(function () {
  'use strict';

  // A page without the bar (the suite's own front page) names the suite's root on the script: data-root="/".
  const SCRIPT_ROOT = document.currentScript && document.currentScript.dataset.root;

  function suiteRoot() {
    // The "Trellis Tools" link in the bar points at the suite's own page: everything else sits beside it.
    const home = document.querySelector('.tt-bar .tt-home');
    if (home) return new URL(home.getAttribute('href') || '/', window.location.href);
    return SCRIPT_ROOT ? new URL(SCRIPT_ROOT, window.location.href) : null;
  }

  function here(tool, root) {
    // The tool this page belongs to: its name in the bar, else the path we are on.
    const mine = (document.querySelector('.tt-bar .tt-module')?.textContent || '').trim().toLowerCase();
    if (mine && tool.name.toLowerCase() === mine) return true;
    const path = new URL(tool.href, root).pathname.replace(/\/$/, '');
    return !!path && window.location.pathname.replace(/\/$/, '').startsWith(path);
  }

  const MAC = /Mac|iPhone|iPad/.test(navigator.platform || navigator.userAgent || '');
  /** The shortcut for digit n, as people read it on their keyboard. */
  function shortcut(n) {
    return MAC ? `\u2303\u21e7${n}` : `Ctrl+Shift+${n}`;
  }

  /** Ctrl+Shift+digit: the digit (0-9), or null when the key is not one of the suite's shortcuts. */
  function digitOf(e) {
    if (!e.ctrlKey || !e.shiftKey || e.altKey || e.metaKey) return null;
    // By where the key is, not what it types: Shift turns 1 into ! (and AZERTY's digits need Shift anyway).
    const m = /^(?:Digit|Numpad)([0-9])$/.exec(e.code || '');
    return m ? Number(m[1]) : null;
  }

  function listen(links, root) {
    window.addEventListener('keydown', (e) => {
      const n = digitOf(e);
      if (n === null) return;
      const href = n === 0 ? root.href : links[n - 1];
      if (!href) return;
      e.preventDefault();
      e.stopPropagation();
      window.location.assign(href);
    }, true);
  }

  async function draw() {
    const bar = document.querySelector('.tt-bar');
    const root = suiteRoot();
    if (!root || document.querySelector('.tt-modules')) return;
    let tools;
    try {
      const res = await fetch(new URL('tools.json', root), { credentials: 'same-origin' });
      if (!res.ok) return;                       // on its own, or signed out: no switcher
      tools = (await res.json()).tools;
    } catch (err) {
      return;
    }
    if (!Array.isArray(tools) || !tools.length) return;
    const shown = tools.filter((tool) => tool && tool.href && tool.name && tool.status !== 'planned');
    if (!bar) {
      // No bar to draw in: only the shortcuts.
      listen(shown.map((tool) => new URL(tool.href, root).href), root);
      return;
    }
    const nav = document.createElement('nav');
    nav.className = 'tt-modules';
    nav.setAttribute('aria-label', 'The suite\'s tools');
    const links = [];
    for (const tool of shown) {
      const mine = here(tool, root);
      const a = document.createElement('a');
      a.className = `tt-module-link${mine ? ' here' : ''}`;
      a.href = new URL(tool.href, root).href;
      links.push(a.href);
      const key = links.length <= 9 ? ` \u00b7 ${shortcut(links.length)}` : '';
      a.title = `${tool.name}${mine ? ' (you are here)' : ''}${key}`;
      if (key) a.setAttribute('aria-keyshortcuts', `Control+Shift+${links.length}`);
      if (mine) a.setAttribute('aria-current', 'page');
      if (tool.image) {
        const img = document.createElement('img');
        img.src = new URL(tool.image, root).href;
        img.alt = '';
        a.appendChild(img);
      }
      const label = document.createElement('span');
      label.textContent = tool.name;
      a.appendChild(label);
      nav.appendChild(a);
    }
    // After the tool's own name and any subtitle, before its tabs.
    const after = bar.querySelector('.tt-sub') || bar.querySelector('.tt-module');
    if (after) after.insertAdjacentElement('afterend', nav); else bar.appendChild(nav);
    const home = bar.querySelector('.tt-home');
    if (home && !/\u00b7/.test(home.title || '')) home.title = `${home.title || 'Trellis Tools'} \u00b7 ${shortcut(0)}`;
    listen(links, root);
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', draw);
  else draw();
}());
