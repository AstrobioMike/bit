#!/usr/bin/env bash
# docs/build-site.sh [serve]: builds the docs site (Zensical, classic variant) from docs/*.md
# (docs/index.md is the home page; the repo's README.md is separate and not part of the site),
# copied into a staging folder with their links to repo-root files rewritten for the site.
# Output: site/ at the repo root (not committed). `build-site.sh serve` previews it locally at http://127.0.0.1:8000/bit/
#
# Needs zensical (`pip install zensical`).
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
gh="https://github.com/AstrobioMike/bit/blob/master"
stage="$repo/.site-src"
rm -rf "$stage"; mkdir -p "$stage/images" "$stage/stylesheets"
# the figures live in the repo's images/ (the README uses them too), so docs pages link to
# ../images/, which becomes images/ on the site; other links out of docs/ go to GitHub
for f in "$repo"/docs/*.md; do
    sed -e 's#](\.\./README\.md)#](index.md)#g' \
        -e "s#](\.\./CHANGELOG\.md)#]($gh/CHANGELOG.md)#g" \
        -e "s#](\.\./bit/#]($gh/bit/#g" \
        -e 's#\(src\|href\)="\.\./images/#\1="images/#g' \
        -e 's#](\.\./images/#](images/#g' \
        "$f" > "$stage/$(basename "$f")"
done
cp "$repo"/images/*.png "$repo"/images/*.pdf "$stage/images/"
cp -r "$repo"/docs/images/. "$stage/images/" 2>/dev/null || true
cp -r "$repo"/docs/stylesheets/. "$stage/stylesheets/"
cd "$repo"
if [ "${1:-}" = "serve" ]; then
    zensical serve -f mkdocs.yml
else
    zensical build -f mkdocs.yml
fi
