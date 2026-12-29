// Replace the homepage's direct MP4 link with a player. Each article gets
// the same controls below its title.
document.addEventListener("DOMContentLoaded", function () {
  // Use pkgdown's search index, autocomplete and slash shortcut.
  const search = document.querySelector(".search");
  const input = document.getElementById("search-input");
  // A 404 can be served at any depth. pkgdown makes its home link absolute.
  if (document.body.classList.contains("template-title-body")) {
    input.dataset.searchIndex = new URL("search.json", document.querySelector(".wordmark").href).href;
  }
  search.hidden = false;
  search.addEventListener("toggle", function () {
    if (search.open) input.focus();
  });
  document.addEventListener("keydown", function (event) {
    if (event.key === "/" && !event.metaKey && !event.ctrlKey && !event.altKey) {
      search.open = true;
    } else if (event.key === "Escape" && search.open) {
      search.open = false;
      search.querySelector("summary").focus();
    }
  });
  document.addEventListener("click", function (event) {
    if (!search.contains(event.target)) search.open = false;
  });

  const current = document.querySelector("#navbar li.active a");
  if (current && !current.hash) {
    current.setAttribute("aria-current", current.pathname === location.pathname ? "page" : "location");
  }

  function player(base, label) {
    var video = document.createElement("video");
    video.className = "explainer";
    video.controls = true;
    video.preload = "none";
    video.playsInline = true;
    video.poster = base + ".jpg";
    video.src = base + ".mp4";
    video.setAttribute("aria-label", label);
    var track = document.createElement("track");
    track.kind = "captions";
    track.srclang = "en";
    track.label = "English";
    track.src = base + ".vtt";
    video.textTracks.addEventListener("change", function () {
      video.classList.toggle("with-captions", track.track.mode === "showing");
    });
    video.appendChild(track);

    // Make the whole poster a keyboard-accessible play button. Hand over
    // to the browser's own controls once playback has been requested.
    var button = document.createElement("button");
    button.type = "button";
    button.className = "film-play";
    var image = document.createElement("img");
    image.src = video.poster;
    image.alt = label;
    button.appendChild(image);
    button.addEventListener("click", function () {
      button.replaceWith(video);
      video.focus({ preventScroll: true });
      video.play().catch(function () {
        // Leave the native controls available if the browser blocked play.
        if (video.error) {
          var direct = document.createElement("a");
          direct.href = video.src;
          direct.textContent = "Open the MP4";
          video.after(direct);
        }
      });
    });
    return button;
  }

  var link = document.querySelector('a[href$="blockqr-explainer.mp4"]');
  var poster = link && link.querySelector("img");
  if (poster) link.replaceWith(player("blockqr-explainer", poster.alt));

  // Each example ships with a poster, video, captions and the R code shown.
  var films = {
    "blockqr": 26, "benchmarks": 29, "large-model": 27, "ex-correlation": 29,
    "ex-clustering": 27, "blas-openmp": 29, "compatibility": 28, "internals": 32
  };
  for (const article of document.querySelectorAll(".article-link")) {
    const stem = article.pathname.split("/").pop().replace(/\.html$/, "");
    if (!Object.prototype.hasOwnProperty.call(films, stem)) continue;
    const poster = document.createElement("img");
    poster.src = "../film-" + stem + ".jpg";
    poster.width = 1920;
    poster.height = 1080;
    poster.alt = "";
    poster.loading = "lazy";
    article.prepend(poster);
  }
  var page = location.pathname.match(/\/articles\/([^\/]+?)(?:\.html)?$/);
  var header = document.querySelector(".page-header");
  var name = page && page[1];
  if (!header || !Object.prototype.hasOwnProperty.call(films, name)) return;
  var title = header.querySelector("h1").textContent.trim();
  var figure = document.createElement("figure");
  figure.className = "film";
  var base = "../film-" + name;
  figure.appendChild(player(base, "Play R demo for " + title));
  var caption = document.createElement("figcaption");
  caption.textContent = "Demo with music (" + films[name] + " seconds). ";
  var code = document.createElement("a");
  code.href = base + ".R";
  code.download = "film-" + name + ".R";
  code.textContent = "Download the R script";
  caption.appendChild(code);
  figure.appendChild(caption);
  const lead = header.closest(".article-lead");
  const intro = document.querySelector(".prose > p:first-child");
  if (intro && !intro.querySelector("img") && intro.textContent.length < 520) {
    header.querySelector("h1").after(intro);
  }
  lead.appendChild(figure);
});
