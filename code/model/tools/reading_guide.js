(() => {
  'use strict';

  const $ = id => document.getElementById(id);
  const sources = JSON.parse($('sources').textContent);
  const byId = new Map(sources.map(source => [source.id, source]));
  const file = $('file'), reader = $('reader'), listing = $('listing');
  const find = $('find'), matches = $('matches'), toc = $('toc');
  const menu = $('menu'), wrap = $('wrap');
  let current = null, lines = [], hits = [], hitIndex = -1, target = null;
  let articleHash = location.hash.startsWith('#src-') ? '' : location.hash;
  let lastLink = null;
  const path = $('path');
  let shortPath = '';
  function showPath(expanded) {
    path.textContent = expanded ? current.path : shortPath;
    path.setAttribute('aria-expanded', String(expanded));
  }
  path.addEventListener('click', () => {
    if (current) showPath(path.getAttribute('aria-expanded') !== 'true');
  });
  function clearSourceHash() {
    if (location.hash.startsWith('#src-')) history.replaceState(null, '', location.href.split('#')[0]);
  }

  const groups = new Map();
  for (const source of sources) {
    let group = groups.get(source.group);
    if (!group) {
      group = document.createElement('optgroup');
      group.label = source.group;
      groups.set(source.group, group);
      file.append(group);
    }
    const option = document.createElement('option');
    option.value = source.id;
    option.textContent = source.name;
    group.append(option);
  }

  // Keep a point in the article fixed when changing the page's column layout.
  function withArticlePosition(change, anchor) {
    const article = $('article'), rect = article.getBoundingClientRect();
    const visibleAnchor = anchor && anchor.isConnected && anchor.getBoundingClientRect().bottom > 0 &&
      anchor.getBoundingClientRect().top < innerHeight;
    const x = Math.max(0, Math.min(innerWidth - 1, (Math.max(0, rect.left) + Math.min(innerWidth, rect.right)) / 2));
    const point = visibleAnchor ? anchor : document.elementFromPoint(x, Math.min(innerHeight - 1, 120));
    const inArticle = point && article.contains(point) ? point : null;
    const y = inArticle ? inArticle.getBoundingClientRect().top : null;
    const oldY = scrollY;
    change();
    if (inArticle) window.scrollBy(0, inArticle.getBoundingClientRect().top - y);
    else window.scrollTo(scrollX, oldY);
  }

  function setReader(open, anchor) {
    if (reader.hidden === !open) return;
    withArticlePosition(() => {
      reader.hidden = !open;
      document.body.classList.toggle('has-reader', open);
    }, anchor);
  }

  function setNav(open) {
    document.body.classList.toggle('toc-open', open);
    document.body.classList.toggle('toc-closed', !open);
    menu.setAttribute('aria-expanded', String(open));
  }
  function navVisible() {
    return getComputedStyle(toc).display !== 'none' && toc.getBoundingClientRect().width > 0;
  }
  menu.addEventListener('click', () => setNav(!navVisible()));
  $('browse').addEventListener('click', () => {
    if (!current && sources.length) loadFile(sources[0].id);
    if (document.body.classList.contains('toc-open')) setNav(false);
    setReader(true, lastLink);
  });
  $('close-reader').addEventListener('click', closeReader);
  function closeReader() {
    setReader(false, lastLink);
    if (location.hash.startsWith('#src-')) {
      if (articleHash) history.replaceState(null, '', articleHash);
      else clearSourceHash();
    }
  }
  document.addEventListener('keydown', event => {
    if (event.key !== 'Escape') return;
    if (document.body.classList.contains('toc-open') && navVisible() &&
        (innerWidth < 1000 || !reader.hidden)) setNav(false);
    else if (!reader.hidden) closeReader();
  });

  function loadFile(id) {
    const source = byId.get(id);
    if (!source) return false;
    current = source;
    file.value = id;
    const parts = source.path.split(/[\\/]/).filter(Boolean);
    const count = source.name.includes('/') ? 3 : 2;
    shortPath = `${source.group} · ${parts.slice(-count).join('/')}`;
    path.title = source.path;
    showPath(false);
    lines = source.text.split(/\r?\n/);
    // A final newline terminates the last line; it does not create a source line.
    if (lines.length > 1 && lines[lines.length - 1] === '') lines.pop();
    find.value = '';
    target = null;
    render();
    listing.scrollTop = 0;
    return true;
  }

  function render() {
    const query = find.value.toLocaleLowerCase();
    hits = [];
    const fragment = document.createDocumentFragment();
    lines.forEach((text, index) => {
      const row = document.createElement('div');
      row.className = 'line';
      row.dataset.n = String(index + 1);
      row.id = `src-${current.id}-L${index + 1}`;
      if (target === index + 1) row.classList.add('target');
      const number = document.createElement('span');
      number.className = 'ln';
      number.setAttribute('aria-hidden', 'true');
      number.textContent = String(index + 1);
      const code = document.createElement('code');
      if (query) {
        const lower = text.toLocaleLowerCase();
        let from = 0, at;
        while ((at = lower.indexOf(query, from)) !== -1) {
          code.append(document.createTextNode(text.slice(from, at)));
          const mark = document.createElement('mark');
          mark.textContent = text.slice(at, at + query.length);
          code.append(mark);
          hits.push({row, mark});
          from = at + query.length;
        }
        code.append(document.createTextNode(text.slice(from)));
      } else {
        const indentation = text.match(/^ {2,}/);
        if (indentation) {
          const indent = document.createElement('span');
          indent.className = 'indent';
          indent.textContent = indentation[0];
          code.append(indent, document.createTextNode(text.slice(indentation[0].length)));
        } else code.textContent = text;
      }
      row.append(number, code);
      fragment.append(row);
    });
    listing.replaceChildren(fragment);
    hitIndex = -1;
    updateMatches();
  }

  function updateMatches() {
    matches.textContent = find.value ? (hits.length ? `${hitIndex < 0 ? 0 : hitIndex + 1} of ${hits.length}` : 'No matches') : '';
    $('previous').disabled = $('next').disabled = !hits.length;
  }
  function showRow(row) {
    // Adjust only the independent source pane, never the article or page.
    const pane = listing.getBoundingClientRect(), box = row.getBoundingClientRect();
    listing.scrollTop += box.top - pane.top - Math.min(24, listing.clientHeight / 4);
  }
  function showHit(index) {
    if (!hits.length) return;
    if (hitIndex >= 0) hits[hitIndex].row.classList.remove('hit');
    hitIndex = (index + hits.length) % hits.length;
    hits[hitIndex].row.classList.add('hit');
    showRow(hits[hitIndex].mark);
    updateMatches();
  }
  find.addEventListener('input', () => { render(); if (hits.length) showHit(0); });
  find.addEventListener('keydown', event => {
    if (event.key === 'Enter') { event.preventDefault(); showHit(hitIndex + (event.shiftKey ? -1 : 1)); }
  });
  $('previous').addEventListener('click', () => showHit(hitIndex - 1));
  $('next').addEventListener('click', () => showHit(hitIndex + 1));
  file.addEventListener('change', () => {
    loadFile(file.value);
    clearSourceHash();
  });
  wrap.addEventListener('click', () => {
    const first = Array.from(listing.children).find(row => row.getBoundingClientRect().bottom >= listing.getBoundingClientRect().top);
    const y = first && first.getBoundingClientRect().top;
    const noWrap = listing.classList.toggle('no-wrap');
    wrap.setAttribute('aria-pressed', String(!noWrap));
    if (first) listing.scrollTop += first.getBoundingClientRect().top - y;
  });

  function openSource(id, line, anchor) {
    if (!byId.has(id)) return;
    if (!current || current.id !== id) loadFile(id);
    else if (find.value) { find.value = ''; render(); }
    if (target !== null) {
      const old = document.getElementById(`src-${id}-L${target}`);
      if (old) old.classList.remove('target');
    }
    target = Math.max(1, Math.min(lines.length, Number(line) || 1));
    const row = document.getElementById(`src-${id}-L${target}`);
    if (row) row.classList.add('target');
    if (document.body.classList.contains('toc-open')) setNav(false);
    setReader(true, anchor);
    if (row) showRow(row);
  }
  document.addEventListener('click', event => {
    const link = event.target.closest('a[data-source][data-line]');
    if (!link || event.button !== 0 || event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
    if (!byId.has(link.dataset.source)) return;
    event.preventDefault();
    if (!location.hash.startsWith('#src-')) articleHash = location.hash;
    lastLink = link;
    if (location.hash !== link.hash) history.pushState(null, '', link.hash);
    openSource(link.dataset.source, link.dataset.line, link);
  });
  function followHistory() {
    const match = location.hash.match(/^#src-(s\d+)-L(\d+)$/);
    if (match) openSource(match[1], match[2], lastLink);
    else {
      articleHash = location.hash;
      if (!reader.hidden) setReader(false, lastLink);
    }
  }
  window.addEventListener('popstate', followHistory);
  if (location.hash.startsWith('#src-')) followHistory();

  const navLinks = Array.from(toc.querySelectorAll('a[href^="#"]'));
  const headings = navLinks.map(link => document.getElementById(decodeURIComponent(link.hash.slice(1))));
  let active = -1, ticking = false;
  function updateNav() {
    ticking = false;
    let next = 0;
    headings.forEach((heading, i) => { if (heading && heading.getBoundingClientRect().top <= 120) next = i; });
    if (next === active || !navLinks[next]) return;
    if (navLinks[active]) navLinks[active].removeAttribute('aria-current');
    active = next;
    const link = navLinks[active];
    link.setAttribute('aria-current', 'location');
    const box = link.getBoundingClientRect(), navBox = toc.getBoundingClientRect();
    if (box.top < navBox.top) toc.scrollTop += box.top - navBox.top;
    else if (box.bottom > navBox.bottom) toc.scrollTop += box.bottom - navBox.bottom;
  }
  window.addEventListener('scroll', () => {
    if (!ticking) { ticking = true; requestAnimationFrame(updateNav); }
  }, {passive: true});
  toc.addEventListener('click', event => {
    if (event.target.closest('a')) {
      if (!reader.hidden) {
        setReader(false, null);
        clearSourceHash();
      }
      if (innerWidth < 1000) setNav(false);
      else {
        document.body.classList.remove('toc-open', 'toc-closed');
        menu.setAttribute('aria-expanded', 'true');
      }
    }
  });
  updateNav();
})();
