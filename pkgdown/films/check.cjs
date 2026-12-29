// Run against the locally served pkgdown site, with Chrome installed.
const { chromium } = require('playwright')
const assert = require('node:assert/strict')
const fs = require('node:fs')
const root = new URL(process.argv[2])

async function test() {
  const browser = await chromium.launch({ channel: 'chrome', args: ['--disable-gpu'] })
  try {
    const page = await browser.newPage({ viewport: { width: 1280, height: 950 } })
    const errors = []
    page.on('pageerror', error => errors.push(error.message))
    // Keep the browser cache enabled as we navigate through the manual.
    // A remote font would make this build dependent on a third party.
    page.on('request', request => {
      if (request.resourceType() === 'font' && new URL(request.url()).origin !== root.origin) {
        errors.push('External font: ' + request.url())
      }
    })
    // Check the exact clipboard payload without replacing the system clipboard.
    await page.addInitScript(() => {
      Object.defineProperty(navigator, 'clipboard', {
        value: { writeText: async text => { window.copied = text } }
      })
    })
    await page.goto(root.href)
    const copy = async id => {
      const button = page.locator('[data-copy="' + id + '"]')
      await button.click()
      assert.equal(await button.innerText(), 'Copied')
      assert.equal(await page.evaluate(() => window.copied), await page.locator('#' + id).textContent())
    }
    await copy('install')
    await page.locator('nav a[href="#try"]').click()
    assert.equal(new URL(page.url()).hash, '#try')
    for (const [panel, id, guide] of [
      ['clustering', 'dist-code', 'ex-clustering'],
      ['regression', 'lm-code', 'large-model'],
      ['correlation', 'cor-code', 'ex-correlation']
    ]) {
      const choice = page.locator('[aria-controls="' + panel + '"]')
      await choice.click()
      assert.equal(await choice.getAttribute('aria-pressed'), 'true')
      assert.equal(await page.locator('.examples > div:visible').getAttribute('id'), panel)
      await copy(id)
      const href = await page.locator('#' + panel + ' > a').getAttribute('href')
      assert.equal(href, 'articles/' + guide + '.html')
    }
    console.log('PASS install, example switching, code copying and guide links')
    const openArticles = async () => {
      await page.locator('#navbar a[href$="articles/index.html"]').click()
      await page.waitForURL(new URL('articles/index.html', root).href)
    }
    await openArticles()
    const articles = await page.locator('.article-link').evaluateAll(
      links => links.map(link => new URL(link.href).pathname.split('/').pop()))
    assert.equal(new Set(articles).size, 8)
    await page.locator('.wordmark').click()
    await page.locator('.film-play').waitFor()
    for (const [index, file] of [null, ...articles].entries()) {
      const base = file ? 'film-' + file.replace(/\.html$/, '') : 'blockqr-explainer'
      if (file) {
        await openArticles()
        await page.locator('.article-link[href="' + file + '"]').click()
        await page.waitForURL(new URL('articles/' + file, root).href)
      }

      const play = page.locator('.film-play')
      await play.waitFor()
      assert.equal(await play.count(), 1)
      const label = await play.locator('img').getAttribute('alt')
      const image = await play.locator('img').evaluate(async img => {
        await img.decode()
        return [img.src, img.naturalWidth, img.naturalHeight]
      })
      assert.deepEqual(image, [new URL(base + '.jpg', root).href, 1920, 1080])

      const downloadLabel = file ? 'Download the R script' : 'Download the timed example'
      const [script] = await Promise.all([
        page.waitForEvent('download'),
        page.getByRole('link', { name: downloadLabel }).click()
      ])
      assert.equal(script.suggestedFilename(), base + '.R')
      assert.deepEqual(fs.readFileSync(await script.path()), fs.readFileSync('pkgdown/assets/' + base + '.R'))

      if (index % 2) {
        await play.focus()
        await page.keyboard.press('Enter')
      } else {
        const box = await play.boundingBox()
        await play.click({ position: { x: box.width * .089, y: box.height * .752 } })
      }
      await page.waitForFunction(() => document.querySelector('video')?.currentTime > .2)
      const video = page.locator('video.explainer')
      assert.ok(await video.evaluate(v => !v.muted && v.volume > 0 && v.webkitAudioDecodedByteCount > 0))
      const seconds = await video.evaluate(v => {
        v.pause()
        v.textTracks[0].mode = 'showing'
        v.currentTime = v.duration - 1
        return v.duration
      })
      if (file) {
        assert.ok((await page.locator('main').innerText()).includes('Demo with music (' + seconds + ' seconds)'))
      } else {
        assert.ok(label.includes(seconds + '-second') && label.includes('music'))
      }
      await page.waitForFunction(() => {
        const v = document.querySelector('video')
        return !v.seeking && v.textTracks[0].activeCues?.length && v.classList.contains('with-captions')
      })
      const meta = await video.evaluate(v => [
        v.currentSrc, v.controls, v.playsInline, v.videoWidth, v.videoHeight,
        v.textTracks[0].activeCues[0].endTime, v.error?.message || null
      ])
      assert.deepEqual(meta, [new URL(base + '.mp4', root).href, true, true, 1920, 1080, seconds, null])
      await video.evaluate(v => { v.textTracks[0].mode = 'disabled' })
      await page.waitForFunction(() => !document.querySelector('video').classList.contains('with-captions'))
      console.log('PASS', base, seconds + 's', 'play, audio, seek, captions, R download')
    }
    await page.locator('.wordmark').click()
    await page.locator('.film-play').waitFor()
    await page.setViewportSize({ width: 375, height: 800 })
    await page.locator('.film-play').click()
    await page.waitForFunction(() => document.querySelector('video')?.currentTime > .2)
    assert.ok(await page.evaluate(() => document.body.scrollWidth <= innerWidth))
    assert.deepEqual(errors, [])
    console.log('PASS navigation and mobile playback')
  } finally {
    await browser.close()
  }
}
test().catch(error => { console.error(error); process.exitCode = 1 })
