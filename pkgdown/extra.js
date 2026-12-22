// On the site, play the explainer in place. The README (and any page without
// JavaScript) shows the poster image linked to the video file instead.
document.addEventListener("DOMContentLoaded", function () {
  var link = document.querySelector('a[href$="blockqr-explainer.mp4"]');
  var poster = link && link.querySelector("img");
  if (!poster) return;
  var video = document.createElement("video");
  video.className = "explainer";
  video.controls = true;
  video.preload = "none";
  video.playsInline = true;
  video.poster = "blockqr-explainer.jpg";
  video.src = "blockqr-explainer.mp4";
  video.setAttribute("aria-label", poster.alt);
  var track = document.createElement("track");
  track.kind = "captions";
  track.srclang = "en";
  track.label = "English";
  track.src = "blockqr-explainer.vtt";
  video.appendChild(track);
  link.replaceWith(video);
});
