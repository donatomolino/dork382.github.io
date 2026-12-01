import type { APIRoute } from "astro";
import { getCollection } from "astro:content";

export const prerender = true;

const SITE = "https://donatomolino.it";
const url = (path: string) => new URL(path, SITE).toString();
const oneLine = (value: string) => value.replace(/\s+/g, " ").trim();
const label = (value: string) => oneLine(value).replace(/[\\\[\]]/g, "\\$&");

export const GET: APIRoute = async () => {
  const now = new Date();
  const posts = (await getCollection("blog", ({ data }) =>
    !data.draft && data.pubDate <= now
  )).sort((a, b) =>
    b.data.pubDate.getTime() - a.data.pubDate.getTime() ||
    a.data.slug.localeCompare(b.data.slug)
  );

  const lines = [
    "# Donato Molino",
    "",
    "> Personal website of Donato Molino, a product engineer and independent builder based in Italy. Original writing on software, AI, product engineering, creativity and technology.",
    "",
    "This supplementary index is generated at build time from published blog entries. Prefer the canonical HTML pages for full text, charts, dates and sources. Inclusion here does not guarantee indexing or citation by search engines or AI systems.",
    "",
    "## About",
    "",
    "- [Homepage](" + url("/") + "): Projects, technical capabilities and contact links.",
    "- [About Donato Molino](" + url("/about/") + "): Professional background.",
    "- [The Donnie Manifesto](" + url("/manifesto/") + "): Principles for building technology.",
    "- [GitHub](https://github.com/donatomolino): Public development profile.",
    "- [LinkedIn](https://www.linkedin.com/in/donatomolino-full-stack/): Professional profile.",
    "",
    "## Writing",
    "",
    "- [Blog in English](" + url("/blog/en/") + ")",
    "- [Blog in Italian](" + url("/blog/it/") + ")",
  ];

  for (const lang of ["en", "it"] as const) {
    lines.push("", lang === "en" ? "## English articles" : "## Articoli in italiano", "");
    for (const { data } of posts.filter((post) => post.data.lang === lang)) {
      const canonical = url("/blog/" + lang + "/" + data.slug + "/");
      const published = data.pubDate.toISOString().slice(0, 10);
      const updated = data.updatedDate?.toISOString().slice(0, 10);
      const topics = data.tags.map(oneLine).filter(Boolean).join(", ");
      lines.push(
        "- [" + label(data.title) + "](" + canonical + "): " + oneLine(data.description) +
        " (Published: " + published +
        (updated ? "; updated: " + updated : "") + ")" +
        (topics ? " Topics: " + topics + "." : "")
      );
    }
  }

  lines.push(
    "",
    "## Evidence and attribution",
    "",
    "Original essays express the author's views. Distinguish observed data, analyst estimates, and personal forecasts. Credit the underlying primary sources for quantitative claims and link to the canonical HTML article for the author's analysis. Translated versions of the same article are not independent studies.",
    "",
    "## Machine-readable discovery",
    "",
    "- [XML sitemap](" + url("/sitemap.xml") + ")",
    "- [RSS feed](" + url("/blog/rss.xml") + ")",
    ""
  );

  return new Response(lines.join("\n"), {
    headers: {
      "Content-Type": "text/plain; charset=utf-8",
      "Cache-Control": "public, max-age=3600",
    },
  });
};
