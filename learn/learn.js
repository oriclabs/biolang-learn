// Shows the code in the reader's language, and searches the list. Without it every language is shown.
const choose = document.getElementById("language"), beside = document.getElementById("beside");
if (choose) {
  // BioLang is saved too when chosen, so a reset is not undone by an older choice kept in this browser.
  // The choice is shared with biolang.dev: a cookie for every biolang.dev site (one for this host elsewhere), with the
  // same language ids. "none" beside is a choice of nothing; no cookie is no choice yet. A choice kept by an older
  // version of this page, in this browser's storage, counts until a new one is made.
  const remembered = (key) => {
    const kept = document.cookie.match(new RegExp(`(?:^|; )biolang_${key}=([^;]*)`));
    if (kept) { try { const v = decodeURIComponent(kept[1]); return key === "beside" && v === "none" ? "" : v; } catch { return null; } }
    try { return localStorage.getItem(key); } catch { return null; }
  };
  const share = (key, value) => {
    let text = `biolang_${key}=${encodeURIComponent(value ?? "")}; Path=/; SameSite=Lax; Max-Age=${value == null ? 0 : 31536000}`;
    if (location.protocol === "https:") text += "; Secure";
    if (/(^|\.)biolang\.dev$/.test(location.hostname)) text += "; Domain=.biolang.dev";
    document.cookie = text;
    try { localStorage.removeItem(key); } catch { /* nothing kept there */ }
  };
  const has = (select, value) => [...select.options].some((o) => o.value === value);
  // The language is a setting of the site: one chosen here is kept in the browser and every page opens in it. A link
  // that asks for a language (?language=python), as the old pages of each language do, wins on the page it opens
  // without changing the setting. Without either, a page opens in
  // JavaScript, which most readers know, or in BioLang where it has none. The language also goes
  // into the address and this page's links, so a link copied from here shows what the reader saw.
  // A lesson about two tools opens with those.
  const first = choose.querySelector("[data-first]")?.value ?? (has(choose, "javascript") ? "javascript" : choose.options[0].value);
  const asked = new URLSearchParams(location.search).get("language");
  // A language the link asked for stays in the address, BioLang too, so a reload or a copied link shows it rather
  // than the setting, until the reader picks one.
  let pinned = has(choose, asked);
  if (pinned) choose.value = asked;
  else choose.value = has(choose, remembered("language")) ? remembered("language") : first;
  const keep = (key, value) => share(key, value || null);
  const carry = () => {
    const language = choose.value === first && !pinned ? null : choose.value;
    const here = new URL(location.href);
    if (language) here.searchParams.set("language", language); else here.searchParams.delete("language");
    try { history.replaceState(null, "", here); } catch { /* opened from disk */ }
    for (const a of document.querySelectorAll("a[href]")) {
      const to = new URL(a.getAttribute("href"), location.href);
      // The home page has no language to choose: a link to it stays plain.
      const home = to.pathname === "/" || to.pathname === "/index.html";
      const page = !home && (to.pathname.endsWith("/") || to.pathname.endsWith(".html"));
      if (to.origin !== location.origin || !page || to.pathname === here.pathname) continue;
      if (language) to.searchParams.set("language", language); else to.searchParams.delete("language");
      a.href = to.href;
    }
  };
  // At first the tool the course itself uses is beside.
  // A tool chosen on another page that this one does not have leaves that same default.
  if (has(beside, remembered("beside"))) beside.value = remembered("beside");
  else beside.value = beside.querySelector("[data-first]")?.value ?? "";
  // Two languages are side by side, except the whole scripts and on a phone, where they are tabs:
  // a long line needs the whole width.
  const narrow = matchMedia("(max-width: 42rem)");
  const show = () => {
    const wanted = (s) => s.dataset.code === choose.value || s.dataset.code === beside.value;
    for (const c of document.querySelectorAll(".code")) {
      c.querySelector(":scope > .tabs")?.remove();
      const shown = [...c.querySelectorAll(":scope > section")].filter(wanted);
      for (const s of c.querySelectorAll(":scope > section")) s.hidden = !wanted(s);
      const tabbed = shown.length === 2 && (c.classList.contains("whole") || narrow.matches);
      c.classList.toggle("two", shown.length === 2 && !tabbed);
      if (!tabbed) continue;
      const tabs = document.createElement("div");
      tabs.className = "tabs";
      tabs.setAttribute("role", "tablist");
      const pick = (id) => {
        c.dataset.tab = id;
        for (const s of shown) s.hidden = s.dataset.code !== id;
        for (const b of tabs.children) b.setAttribute("aria-selected", String(b.dataset.tab === id));
      };
      for (const s of shown) {
        const b = document.createElement("button");
        b.type = "button";
        b.setAttribute("role", "tab");
        b.dataset.tab = s.dataset.code;
        b.textContent = s.querySelector("h4").firstChild.textContent.trim();
        b.addEventListener("click", () => pick(s.dataset.code));
        tabs.append(b);
      }
      c.prepend(tabs);
      pick(shown.some((s) => s.dataset.code === c.dataset.tab) ? c.dataset.tab : choose.value);
    }
    level();
    // What the text says for one language only is shown to those who read it.
    for (const n of document.querySelectorAll("[data-only]")) n.hidden = n.dataset.only !== choose.value;
    carry();
  };
  // Two programs side by side start level: their headings take the same height, and in a lesson of "pairs" each
  // piece of a step takes the height of the taller of it and the same piece of the other, so they stay beside
  // each other however their lines wrap. Two setups side by side are levelled row by row the same way: what
  // each needs, installs, checks, downloads, fetches and runs.
  const level = () => {
    for (const c of document.querySelectorAll(".code")) {
      const shown = [...c.querySelectorAll(":scope > section")].filter((s) => !s.hidden);
      const heads = shown.map((s) => s.querySelector("h4")), cols = shown.map((s) => [...s.querySelectorAll(".piece")]);
      const rows = shown.map((s) => [...s.querySelectorAll(":scope > [data-row]")]);
      for (const e of [...heads, ...cols.flat(), ...rows.flat()]) if (e) e.style.minHeight = "";
      if (!c.classList.contains("two") || shown.length !== 2) continue;
      const even = (a, b) => { const h = Math.max(a.offsetHeight, b.offsetHeight); a.style.minHeight = b.style.minHeight = `${h}px`; };
      if (heads[0] && heads[1]) even(heads[0], heads[1]);
      if (cols[0].length === cols[1].length) cols[0].forEach((p, k) => even(p, cols[1][k]));
      for (const r of rows[0]) {
        const other = rows[1].find((x) => x.dataset.row === r.dataset.row);
        if (other) even(r, other);
      }
    }
  };
  let waiting = false;
  addEventListener("resize", () => { if (!waiting) { waiting = true; requestAnimationFrame(() => { waiting = false; level(); }); } });
  document.fonts?.ready.then(level);
  narrow.addEventListener("change", show);
  choose.addEventListener("change", () => { pinned = false; keep("language", choose.value); show(); });
  // Back to the start: BioLang, with nothing beside it.
  document.getElementById("only-biolang")?.addEventListener("click", () => {
    choose.value = "biolang";
    pinned = false;
    beside.value = "";
    keep("language", "biolang");
    share("beside", "none");
    show();
  });
  beside.addEventListener("change", () => { share("beside", beside.value || "none"); show(); });
  show();
}
const search = document.getElementById("search");
if (search) {
  const filters = [...document.querySelectorAll("[data-filter]")], asked = new URLSearchParams(location.search);
  let category = filters.some((f) => f.dataset.filter === asked.get("category")) ? asked.get("category") : "";
  search.value = asked.get("q") ?? "";
  // Home: the kinds shown, and the page of the one list.
  const kinds = [...document.querySelectorAll("[data-show]")], results = document.getElementById("results"), size = 10;
  const off = new Set((asked.get("hide") ?? "").split(",").filter((k) => kinds.some((b) => b.dataset.show === k)));
  let page = Math.max(0, Number(asked.get("page") ?? 1) - 1) || 0;
  if (kinds.length) kinds[0].parentElement.hidden = false;
  const find = () => {
    const words = search.value.toLowerCase().split(/\s+/).filter(Boolean);
    let shown = 0;
    // Single lessons are listed only for a search or a category; otherwise the courses stand for them.
    const asking = words.length > 0 || category !== "";
    for (const item of document.querySelectorAll("[data-words]")) {
      // A row for browsing (a topic of notebooks) gives way to the single entries while searching.
      item.hidden = (item.dataset.browse !== undefined && asking) || (item.dataset.lesson !== undefined && !asking) || off.has(item.dataset.kind) || (category !== "" && !item.dataset.category.split("|").includes(category)) || !words.every((w) => item.dataset.words.includes(w));
      if (!item.hidden) shown += 1;
    }
    // A long list shows its first few until asked for all, or until a search narrows it.
    for (const list of document.querySelectorAll("[data-few]")) {
      const few = Number(list.dataset.few), items = [...list.children].filter((i) => !i.hidden);
      const cut = !asking && !list.dataset.all && items.length > few;
      items.forEach((i, n) => { if (cut && n >= few) i.hidden = true; });
      if (more) more.hidden = !cut;
    }
    for (const part of document.querySelectorAll("main section")) {
      if (!part.querySelector("[data-words]")) continue;
      part.hidden = !part.querySelector("[data-words]:not([hidden])") || (part.dataset.results !== undefined && !asking);
    }
    for (const f of filters) f.setAttribute("aria-pressed", String(f.dataset.filter === category));
    if (results) {
      const found = [...results.children].filter((i) => !i.hidden), pages = Math.max(1, Math.ceil(found.length / size));
      page = Math.min(page, pages - 1);
      found.forEach((i, n) => { i.hidden = n < page * size || n >= (page + 1) * size; });
      document.getElementById("count").textContent = found.length ? `${found.length} ${asking ? "found" : "in all"}${pages > 1 ? `, ${page * size + 1} to ${Math.min(found.length, (page + 1) * size)} shown` : ""}` : "";
      document.getElementById("pager").hidden = pages < 2;
      document.getElementById("page").textContent = `Page ${page + 1} of ${pages}`;
      document.getElementById("previous").disabled = page === 0;
      document.getElementById("next").disabled = page >= pages - 1;
      for (const b of kinds) b.setAttribute("aria-pressed", String(!off.has(b.dataset.show)));
      // Each topic counts what it would show, with the kinds and the search as they are.
      const counted = [...results.children].filter((i) => !off.has(i.dataset.kind) && (i.dataset.lesson === undefined || words.length > 0) && words.every((w) => i.dataset.words.includes(w)));
      for (const f of filters) {
        if (!f.dataset.filter) continue;
        f.dataset.name ??= f.textContent.replace(/ \(\d+\)$/, "");
        const n = counted.filter((i) => i.dataset.category.split("|").includes(f.dataset.filter)).length;
        f.textContent = `${f.dataset.name} (${n})`;
        f.hidden = n === 0 && f.dataset.filter !== category;
      }
    }
    document.getElementById("none").hidden = document.querySelectorAll("[data-words]:not([hidden])").length > 0;
    // The address keeps the search, so that it can be shared.
    const now = new URLSearchParams();
    if (search.value.trim()) now.set("q", search.value.trim());
    if (category) now.set("category", category);
    if (off.size) now.set("hide", [...off].join(","));
    if (page > 0) now.set("page", String(page + 1));
    try { history.replaceState(null, "", `${now.size ? `?${now}` : location.pathname}${location.hash}`); } catch { /* opened from disk */ }
  };
  const more = document.getElementById("more");
  more?.addEventListener("click", () => { more.closest("section").querySelector("[data-few]").dataset.all = "yes"; find(); });
  for (const f of filters) f.addEventListener("click", () => { category = f.dataset.filter; page = 0; find(); });
  // A kind button shows or hides its kind; the last one shown stays.
  for (const b of kinds) b.addEventListener("click", () => {
    if (off.has(b.dataset.show)) off.delete(b.dataset.show); else if (off.size < kinds.length - 1) off.add(b.dataset.show);
    page = 0; find();
  });
  const turn = (step) => { page += step; find(); results.scrollIntoView({ block: "start" }); };
  document.getElementById("previous")?.addEventListener("click", () => turn(-1));
  document.getElementById("next")?.addEventListener("click", () => turn(1));
  search.addEventListener("input", () => { page = 0; find(); });
  find();
}
for (const pre of document.querySelectorAll("pre")) {
  const block = document.createElement("div"), copy = document.createElement("button");
  block.className = "block";
  copy.type = "button";
  copy.textContent = "Copy";
  copy.addEventListener("click", async () => {
    try { await navigator.clipboard.writeText(pre.textContent); copy.textContent = "Copied"; } catch { copy.textContent = "Select and copy"; }
    setTimeout(() => { copy.textContent = "Copy"; }, 1500);
  });
  pre.replaceWith(block);
  block.append(pre, copy);
}
const theme = document.getElementById("theme");
if (theme && window.BioLangTheme) {
  // A moon offers the dark colours, a sun the light ones.
  const moon = '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M21 12.8A9 9 0 1 1 11.2 3a7 7 0 0 0 9.8 9.8z"/></svg>';
  const sun = '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" aria-hidden="true"><circle cx="12" cy="12" r="4.5"/><path d="M12 1.5v2.5M12 20v2.5M4.6 4.6l1.8 1.8M17.6 17.6l1.8 1.8M1.5 12H4M20 12h2.5M4.6 19.4l1.8-1.8M17.6 6.4l1.8-1.8"/></svg>';
  const name = () => { const dark = BioLangTheme.get() === "dark"; theme.innerHTML = dark ? sun : moon; const label = dark ? "Use the light colours" : "Use the dark colours"; theme.setAttribute("aria-label", label); theme.title = label; };
  theme.hidden = false;
  theme.addEventListener("click", () => BioLangTheme.toggle());
  document.addEventListener("biolang:theme", name);
  name();
}
// On a phone the contents start closed, above the lesson.
const contents = document.querySelector(".toc");
if (contents && matchMedia("(max-width: 69.99rem)").matches) contents.open = false;
// The contents mark the section being read: the last one whose heading is above the middle of the screen.
if (contents) {
  const links = [...contents.querySelectorAll("a[href^='#']")];
  const sections = links.map((a) => document.getElementById(decodeURIComponent(a.hash.slice(1))));
  let shown = null;
  const mark = () => {
    let at = 0;
    sections.forEach((s, i) => { if (s && s.getBoundingClientRect().top < innerHeight / 2) at = i; });
    if (links[at] === shown) return;
    shown?.removeAttribute("aria-current");
    shown = links[at];
    shown.setAttribute("aria-current", "location");
  };
  addEventListener("scroll", () => requestAnimationFrame(mark), { passive: true });
  mark();
}
// The header marks the part of the site the page is in.
// Paths are read from the site's root, the brand link's folder, so a copy in another folder marks the same.
const root = new URL(".", document.querySelector(".top .brand")?.href ?? location.href).pathname;
const inSite = (path) => (path.startsWith(root) ? path.slice(root.length) : path).split("/").filter(Boolean);
for (const a of document.querySelectorAll(".top .sections a")) {
  if (new URL(a.href).origin !== location.origin) continue;
  const part = inSite(new URL(a.href).pathname)[0];
  if (part && part !== "index.html" && inSite(location.pathname)[0] === part) a.setAttribute("aria-current", "page");
}
