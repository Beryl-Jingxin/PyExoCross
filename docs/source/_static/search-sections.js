document.addEventListener("DOMContentLoaded", () => {
    const results = document.querySelector("#search-results");
    const query = new URLSearchParams(location.search).get("q")?.trim().toLowerCase();
    if (!results || !query) return;

    const seen = new Set();
    const observer = new MutationObserver(() => {
        const index = typeof Search !== "undefined" ? Search._index : null;
        if (!index?.alltitles) return;

        for (const link of results.querySelectorAll("ul.search > li > a")) {
            const url = new URL(link.href);
            url.hash = "";
            if (seen.has(url.href)) continue;
            seen.add(url.href);

            const page = index.docnames.findIndex(name =>
                new URL(name + DOCUMENTATION_OPTIONS.LINK_SUFFIX, location.href).pathname === url.pathname);
            const sections = document.createElement("ul");
            sections.className = "search-sections";
            for (const [heading, locations] of Object.entries(index.alltitles)) {
                if (!heading.toLowerCase().includes(query)) continue;
                for (const [doc, anchor] of locations) {
                    if (doc !== page || !anchor) continue;
                    const item = sections.appendChild(document.createElement("li"));
                    const section = item.appendChild(document.createElement("a"));
                    section.href = url.href + "#" + anchor;
                    section.textContent = heading;
                }
            }
            if (sections.children.length) link.parentElement.append(sections);
        }
    });
    observer.observe(results, { childList: true, subtree: true });
});
