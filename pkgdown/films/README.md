# Making the blockqr demos

The site uses the checked-in MP4s, posters, WebVTT captions and commented R scripts in
`pkgdown/assets`. A normal pkgdown build needs no encoder or Node dependencies.

The nine films use different edits of an original instrumental score made with
Sound. The mix uses 48 kHz stereo AAC and targets −19.5 LUFS. Each player waits
for the viewer to press play. The demonstrations need no spoken narration.

## Recreate the recordings

Run the commands below from the repository root. The original capture used R 4.5.2
with this package installed, jsonlite, an Apple M1 Pro and OpenBLAS with one
thread. The package was compiled without OpenMP. The installation example checks
these assumptions so that its text matches its readings. On another setup, adapt
the machine labels and checks before recording.

Rendering uses Node 22 with `@napi-rs/canvas` 0.1.100, FFmpeg with libx264, ffprobe and
the macOS fonts Iowan Old Style, Avenir Next and Menlo. The browser check uses
Playwright and Chrome. Install these tools outside the package and make the
Node modules available to Node's module resolver.

```sh
takes=$(mktemp -d)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript pkgdown/films/record.R "$takes"
PREVIEW=1 node pkgdown/films/render.cjs "$takes"
node pkgdown/films/render.cjs "$takes"
```

The first command evaluates the examples, writes the downloadable scripts and
saves results and plot data in the temporary directory. The timed calls will
vary. Run the timing on an idle machine. The benchmark comparison reads the
package's stored single-thread measurements. The other articles use the examples
in the vignettes or small demonstrations of the same operations.

For a normal re-render, keep the existing MP4s in place. The renderer reads
the finished soundtrack from each file and copies it unchanged into the new
video. If you change the running time, first supply a matching audio track in
the MP4. The renderer checks duration before replacing a file.

Preview mode writes one JPEG per shot to the temporary directory. Check the
labels and numbers before encoding. To render one video, append its stem, for
example `film-ex-clustering`. If a duration changes, update the article length in
`pkgdown/extra.js` or the homepage length in `pkgdown/templates/content-home.html`
and `README.md`. Keep the homepage chart and its caption in sync with the
measurements in `pkgdown/assets/blockqr-explainer.R`.

## Check playback

Build the site with `pkgdown::build_site()`, serve `docs/` locally with byte
range support, then run the browser check using the server's URL.

```sh
node pkgdown/films/check.cjs http://127.0.0.1:8081/
```

The check switches between the homepage examples and verifies each Copy button.
It navigates to every article, checks audible playback of each demo, seeks to
its final caption and compares the downloaded script to the checked-in file.
