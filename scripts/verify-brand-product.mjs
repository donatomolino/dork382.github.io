/**
 * QA for the approved SVG identity and the single SwooshMania product.
 * Run against production Astro preview at http://127.0.0.1:4322.
 */
import assert from "node:assert/strict";
import fs from "node:fs/promises";
import { chromium } from "playwright";

const url = "http://127.0.0.1:4322";
const output = "artifacts/brand-product";
await fs.mkdir(output, { recursive: true });
// GitHub's Ubuntu runner already ships Chrome; avoid reinstalling OS dependencies.
const browser = await chromium.launch({ headless: true, channel: "chrome" });

async function checkOverflow(page, name) {
  const geometry = await page.evaluate(() => ({
    contentWidth: document.documentElement.scrollWidth,
    viewportWidth: document.documentElement.clientWidth,
    overflowing: [...document.querySelectorAll("main *")].filter(el => el.getBoundingClientRect().right > document.documentElement.clientWidth + 2).slice(0, 8).map(el => el.tagName + "." + (typeof el.className === "string" ? el.className : "")),
  }));
  assert.ok(geometry.contentWidth <= geometry.viewportWidth + 2,
    name + ": unexpected horizontal scrolling " + JSON.stringify(geometry));
}

try {
  for (const width of [375, 800, 1440]) {
    const context = await browser.newContext({
      viewport: { width, height: width < 600 ? 780 : 900 },
      deviceScaleFactor: 1,
      reducedMotion: "no-preference"
    });
    const page = await context.newPage();
    const pageErrors = [];
    page.on("pageerror", error => pageErrors.push(error.message));

    await page.goto(url + "/", { waitUntil: "networkidle" });
    assert.equal(await page.locator(".home-brand .site-brand-mark").count(), 1,
      width + ": brand mark missing from homepage header");
    assert.equal(await page.locator(".home-brand .brand-wordmark").textContent(), "donatomolino.it");
    assert.equal(await page.locator(".home-brand .brand-domain").evaluate(el => getComputedStyle(el).color), "rgb(33, 73, 216)");
    assert.equal(await page.locator("#reactive-dot-grid").count(), 1);
    const heroEmail = page.locator(".hero-identity .hero-email");
    assert.equal(await heroEmail.textContent(), "donatomolino@proton.me");
    const emailHref = new URL(await heroEmail.getAttribute("href"));
    assert.equal(emailHref.protocol, "mailto:");
    assert.equal(emailHref.pathname, "donatomolino@proton.me");
    assert.equal(emailHref.searchParams.get("subject"), "An idea worth exploring");
    assert.ok(emailHref.searchParams.get("body").includes("I have an idea I'd love to discuss with you."));
    assert.equal(await page.locator(".hero-contact-invite a").getAttribute("href"), await heroEmail.getAttribute("href"));
    const nameBottom = await page.locator("#home-title").evaluate(el => el.getBoundingClientRect().bottom);
    const emailTop = await heroEmail.evaluate(el => el.getBoundingClientRect().top);
    assert.ok(emailTop >= nameBottom, width + ": email must appear below the name");
    assert.equal(await page.locator(".featured-product").count(), 1,
      width + ": exactly one featured product expected");
    assert.equal(await page.locator("#swooshmania-title").textContent().then(x => x?.trim()), "SwooshMania.");
    for (const label of ["Unique demo players", "Steam wishlists", "Planned release"]) {
      assert.equal(await page.getByText(label, { exact: true }).count(), 1,
        width + ": missing product metric " + label);
    }
    assert.ok((await page.locator(".featured-product-stats").innerText()).includes("2027"));
    assert.ok((await page.locator(".featured-product-note").innerText()).includes("September 2026"));
    assert.equal(await page.locator(".featured-product-primary").getAttribute("href"),
      "https://store.steampowered.com/app/3560590/SwooshMania/");
    assert.ok((await page.locator("head link[rel=icon]").getAttribute("href")).includes("favicon.svg"));
    const dimensions = await page.locator(".site-brand-mark").evaluate(el => ({
      width: el.getBoundingClientRect().width,
      height: el.getBoundingClientRect().height,
    }));
    assert.ok(dimensions.width >= 24 && dimensions.height >= 24, "logo must be legible in header");
    const companion = page.getByRole("button", { name: "Say hello to the companion" });
    await companion.waitFor({ state: "visible" });
    const companionCanvas = companion.locator('canvas[data-bot-avatar="star"]');
    await companionCanvas.waitFor({ state: "visible" });
    await page.waitForFunction(() => {
      const canvas = document.querySelector(".hero-companion-button canvas");
      return canvas && canvas.width > 0 && Number(getComputedStyle(canvas).opacity) > 0.9 &&
        canvas.getContext("2d").getImageData(0, 0, canvas.width, canvas.height).data.some((value, i) => i % 4 === 3 && value > 0);
    });
    assert.equal(await companionCanvas.getAttribute("data-face"), "eyes");
    const stage = await page.locator(".hero-squircle").evaluate(el => ({
      x: getComputedStyle(el).overflowX,
      y: getComputedStyle(el).overflowY,
    }));
    assert.equal(stage.x, "clip", width + ": horizontal canvas overscan must be contained");
    assert.equal(stage.y, "visible", width + ": jumping star must not be clipped vertically");
    await companion.hover();
    // Record red-body bounds across the entire jump, not just its resting frame.
    const jump = await companion.evaluate(async button => {
      const canvas = button.querySelector("canvas");
      const ctx = canvas.getContext("2d", { willReadFrequently: true });
      const readBounds = () => {
        const { width: w, height: h } = canvas;
        const { data } = ctx.getImageData(0, 0, w, h);
        let top = h, bottom = -1;
        for (let y = 0; y < h; y++) {
          for (let x = 0; x < w; x++) {
            const i = (y * w + x) * 4;
            if (data[i + 3] > 128 && data[i] > 100 && data[i] > data[i + 1] * 1.4 && data[i] > data[i + 2] * 1.4) {
              top = Math.min(top, y);
              bottom = y;
              break;
            }
          }
        }
        return { top, bottom, height: h };
      };
      const before = readBounds();
      button.click();
      const frames = [];
      const start = performance.now();
      while (performance.now() - start < 1300) {
        await new Promise(resolve => setTimeout(resolve, 45));
        frames.push(readBounds());
      }
      return { before, frames };
    });
    assert.ok(jump.frames.length > 3, width + ": jump frames missing");
    assert.ok(jump.frames.some(frame => frame.top < jump.before.top - frame.height * 0.02),
      width + ": companion did not jump");
    assert.ok(jump.frames.every(frame => frame.top > 1 && frame.bottom >= frame.top && frame.bottom < frame.height - 1),
      width + ": red star touched the canvas boundary during jump");
    await companion.focus();
    await page.keyboard.press("Enter");
    await checkOverflow(page, width + " homepage");
    const grid = page.locator("#reactive-dot-grid");
    if (await grid.isVisible()) {
      const before = await grid.evaluate(el => el.toDataURL());
      await page.mouse.move(width / 2, 220);
      await page.waitForTimeout(300);
      const after = await grid.evaluate(el => el.toDataURL());
      assert.notEqual(after, before, "dot grid should respond to mouse");
    }

    await page.screenshot({ path: output + "/home-" + width + ".png", fullPage: true });

    await page.locator(".home-brand").hover();
    await page.waitForTimeout(280);
    const hovered = await page.locator(".site-brand-mark").evaluate(el =>
      getComputedStyle(el).transform);
    assert.notEqual(hovered, "none", width + ": hover motion not active");
    await page.screenshot({ path: output + "/hover-" + width + ".png" });

    assert.deepEqual(pageErrors, [], width + ": runtime errors");
    console.log("PASS homepage + brand hover at", width, "px");
    await context.close();
  }

  const context = await browser.newContext({ viewport: { width: 375, height: 780 } });
  const page = await context.newPage();
  for (const route of ["/blog/en/", "/blog/it/", "/manifesto/"]) {
    await page.goto(url + route, { waitUntil: "domcontentloaded" });
    assert.equal(await page.locator(".site-brand-mark").count(), 1,
      route + ": shared brand mark missing");
    await checkOverflow(page, route);
    await page.screenshot({
      path: output + "/" + route.replaceAll("/", "_") + ".png",
      fullPage: false,
    });
    console.log("PASS", route);
  }
  await context.close();

  const reducedContext = await browser.newContext({ reducedMotion: "reduce" });
  const reducedPage = await reducedContext.newPage();
  await reducedPage.goto(url + "/", { waitUntil: "domcontentloaded" });
  assert.equal(await reducedPage.locator("#reactive-dot-grid").isVisible(), false);
  const motion = await reducedPage.locator(".site-brand-mark").evaluate(el => ({
    transition: getComputedStyle(el).transitionDuration,
    viewTransitionName: getComputedStyle(el).viewTransitionName,
  }));
  assert.equal(motion.transition, "0s", "reduced-motion should suppress hover transition");
  assert.equal(motion.viewTransitionName, "none", "reduced-motion should suppress shared transition");
  console.log("PASS reduced-motion", motion);
  await reducedContext.close();
  console.log("IDENTITY & PRODUCT QA PASSED");
} finally {
  await browser.close();
}
