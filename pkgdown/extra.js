// Film players. The home page README shows a poster linked to the video file,
// which is swapped for a player here; each article gets its film under the title.
document.addEventListener("DOMContentLoaded", function () {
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
    video.appendChild(track);
    return video;
  }

  var link = document.querySelector('a[href$="blockqr-explainer.mp4"]');
  var poster = link && link.querySelector("img");
  if (poster) link.replaceWith(player("blockqr-explainer", poster.alt));

  // Lengths in seconds. Files are film-<article>.mp4, .jpg and .vtt.
  var films = {
    "blockqr": 98, "benchmarks": 91, "large-model": 73, "ex-correlation": 73,
    "ex-clustering": 79, "blas-openmp": 102, "compatibility": 94, "internals": 111
  };
  var page = location.pathname.match(/\/articles\/([^\/]+?)(?:\.html)?$/);
  var header = document.querySelector(".page-header");
  var name = page && page[1];
  if (!header || !Object.prototype.hasOwnProperty.call(films, name)) return;
  var title = header.querySelector("h1").textContent.trim();
  var figure = document.createElement("figure");
  figure.className = "film";
  figure.appendChild(player("../film-" + name, "Video summary: " + title));
  var caption = document.createElement("figcaption");
  caption.textContent = films[name] + "-second video summary of this page, with sound and captions.";
  figure.appendChild(caption);
  header.after(figure);
});
