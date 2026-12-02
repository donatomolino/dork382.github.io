"""Validate all public RSS feeds and their discoverable links in the static build."""
from pathlib import Path
from html.parser import HTMLParser
from email.utils import parsedate_to_datetime
import xml.etree.ElementTree as ET

DIST = Path("dist")
SITE = "https://donatomolino.it"
DC = "{http://purl.org/dc/elements/1.1/}"
ATOM = "{http://www.w3.org/2005/Atom}"
PATHS = {None: "/blog/rss.xml", "en": "/blog/en/rss.xml", "it": "/blog/it/rss.xml"}

def read_feed(lang):
    path = PATHS[lang]
    root = ET.parse(DIST / path.lstrip("/")).getroot()
    assert root.tag == "rss" and root.get("version") == "2.0", path
    channel = root.find("channel")
    assert channel is not None
    assert channel.findtext("title") and channel.findtext("description")
    self_link = channel.find(ATOM + "link")
    assert self_link is not None and self_link.get("href") == SITE + path
    assert self_link.get("rel") == "self"
    if lang:
        assert channel.findtext("language") == lang
    urls = set()
    dates = []
    for item in channel.findall("item"):
        url = item.findtext("link")
        language = item.findtext(DC + "language")
        assert language in ("it", "en")
        assert not lang or language == lang, (path, url)
        assert url.startswith(SITE + "/blog/" + language + "/"), url
        assert item.findtext("guid") == url and url not in urls
        assert item.findtext("title") and item.findtext("description")
        assert (DIST / url.removeprefix(SITE).strip("/") / "index.html").is_file(), url
        dates.append(parsedate_to_datetime(item.findtext("pubDate")))
        urls.add(url)
    assert dates == sorted(dates, reverse=True), path
    assert urls, path
    return urls

en, it, all_posts = read_feed("en"), read_feed("it"), read_feed(None)
assert not en & it
assert all_posts == en | it

class FeedLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.discovery = []
        self.visible = set()
    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == "link" and a.get("rel") == "alternate" and a.get("type") == "application/rss+xml":
            self.discovery.append(a.get("href"))
        if tag == "a" and a.get("href") in PATHS.values():
            self.visible.add(a["href"])

for lang, page in [(None, DIST / "index.html")] + [
    (lang, DIST / "blog" / lang / "index.html") for lang in ("en", "it")
] + [(url.split("/blog/")[1].split("/")[0], DIST / url.removeprefix(SITE).strip("/") / "index.html") for url in sorted(all_posts)]:
    parser = FeedLinks()
    parser.feed(page.read_text(encoding="utf-8"))
    assert set(parser.discovery) == set(PATHS.values()), (page, parser.discovery)
    assert parser.visible == set(PATHS.values()), (page, parser.visible)
    if lang:
        assert parser.discovery[0] == PATHS[lang], page

print(f"RSS verified: {len(en)} EN, {len(it)} IT, {len(all_posts)} combined; discovery and links OK.")
