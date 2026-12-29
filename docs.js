(function () {
  // Keep wide data tables scrollable without widening the page.
  for (const table of document.querySelectorAll("main table")) {
    const frame = document.createElement("div");
    frame.className = "table-frame";
    table.before(frame);
    frame.appendChild(table);
  }

  const topic = document.querySelector(".template-reference-topic .page-header");
  if (topic) {
    const back = document.createElement("a");
    back.href = "index.html";
    back.className = "back-link";
    back.textContent = "← Function reference";
    topic.prepend(back);
  }

  // Reuse the section links that pkgdown builds, including nested headings.
  // On small screens put them just after the title, above the reading column.
  window.jQuery(function () {
    const toc = document.getElementById("toc");
    if (!toc) return;
    const aside = toc.closest("aside");
    const list = toc.querySelector("ul");
    if (!list || !list.querySelector("a")) {
      aside.hidden = true;
      return;
    }
    const title = toc.querySelector("h2");
    const label = title.textContent;
    const toggle = document.createElement("button");
    toggle.type = "button";
    toggle.className = "toc-toggle";
    toggle.textContent = label;
    list.id = "section-links";
    toggle.setAttribute("aria-controls", list.id);

    const desktop = aside.parentElement;
    const mobile = matchMedia("(max-width: 880px)");
    function setExpanded(open) {
      toggle.setAttribute("aria-expanded", String(open));
      list.hidden = !open;
    }
    function placeContents() {
      if (mobile.matches) {
        title.replaceChildren(toggle);
        if (desktop.classList.contains("row")) {
          desktop.querySelector(".page-header").after(aside);
        } else {
          desktop.prepend(aside);
        }
      } else {
        title.textContent = label;
        desktop.appendChild(aside);
      }
      setExpanded(!mobile.matches);
    }
    toggle.addEventListener("click", () => setExpanded(list.hidden));
    list.addEventListener("click", event => {
      if (mobile.matches && event.target.closest("a")) setExpanded(false);
    });
    mobile.addEventListener("change", placeContents);
    placeContents();
  });
})();
