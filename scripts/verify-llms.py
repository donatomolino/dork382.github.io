"""Check the generated AI discovery index against the public XML sitemap."""
from collections import Counter
from pathlib import Path
import re
import xml.etree.ElementTree as ET

dist = Path("dist")
index = (dist / "llms.txt").read_text(encoding="utf-8")
root = ET.parse(dist / "sitemap.xml").getroot()
pattern = r"https://donatomolino\.it/blog/(?:en|it)/[a-z0-9-]+/"
expected = {
    loc.text for loc in root.findall(".//{http://www.sitemaps.org/schemas/sitemap/0.9}loc")
    if loc.text and re.fullmatch(pattern, loc.text)
}
actual = Counter(re.findall(r"\]\((" + pattern + r")\)", index))
assert expected, "No published blog articles in sitemap"
assert set(actual) == expected, (
    f"llms.txt differs from sitemap; missing={expected - set(actual)}, "
    f"unexpected={set(actual) - expected}"
)
assert all(n == 1 for n in actual.values()), "Duplicate article URLs"
assert index.startswith("# Donato Molino\n"), "Missing site heading"
for link in actual:
    relative = link.removeprefix("https://donatomolino.it/")
    assert (dist / relative / "index.html").is_file(), f"Missing page: {link}"
print(f"llms.txt verified: {len(expected)} published canonical article URLs")
