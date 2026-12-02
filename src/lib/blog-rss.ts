import { getCollection } from "astro:content";

export type FeedLanguage = "en" | "it";
const SITE = "https://donatomolino.it";
const escapeXml = (value: string) =>
  value.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");

export async function buildBlogFeed(lang?: FeedLanguage) {
  const now = new Date();
  const posts = (await getCollection("blog", ({ data }) =>
    !data.draft && data.pubDate <= now && (!lang || data.lang === lang)
  )).sort((a, b) => b.data.pubDate.getTime() - a.data.pubDate.getTime());

  const title = lang === "it" ? "Donato Molino — Blog (Italiano)" :
    lang === "en" ? "Donato Molino — Blog (English)" : "Donato Molino — Blog (EN & IT)";
  const description = lang === "it"
    ? "Articoli originali su software, AI, ingegneria del prodotto e futuro della tecnologia."
    : "Original writing on software, AI, product engineering and the future of technology.";
  const base = lang ? SITE + "/blog/" + lang + "/" : SITE + "/blog/";
  const self = base + "rss.xml";
  const items = posts.map(({ data: { title, description, pubDate, lang, slug } }) => {
    const url = SITE + "/blog/" + lang + "/" + slug + "/";
    return [
      "<item>",
      "<title>" + escapeXml(title) + "</title>",
      "<link>" + escapeXml(url) + "</link>",
      '<guid isPermaLink="true">' + escapeXml(url) + "</guid>",
      "<description>" + escapeXml(description) + "</description>",
      "<pubDate>" + pubDate.toUTCString() + "</pubDate>",
      "<dc:language>" + lang + "</dc:language>",
      "</item>",
    ].join("");
  }).join("\n");

  const rss = '<?xml version="1.0" encoding="UTF-8"?>\n' +
    '<rss version="2.0" xmlns:atom="http://www.w3.org/2005/Atom" xmlns:dc="http://purl.org/dc/elements/1.1/"><channel>' +
    "<title>" + escapeXml(title) + "</title>" +
    "<link>" + escapeXml(base) + "</link>" +
    "<description>" + escapeXml(description) + "</description>" +
    (lang ? "<language>" + lang + "</language>" : "") +
    '<atom:link href="' + escapeXml(self) + '" rel="self" type="application/rss+xml"/>' +
    (posts.length ? "<lastBuildDate>" + new Date(Math.max(...posts.map(({ data }) => (data.updatedDate ?? data.pubDate).getTime()))).toUTCString() + "</lastBuildDate>" : "") +
    "\n" + items + "\n</channel></rss>";

  return new Response(rss, { headers: { "Content-Type": "application/rss+xml; charset=utf-8" } });
}
