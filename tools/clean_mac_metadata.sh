#!/bin/bash
# Remove macOS "._*" metadata files (AppleDouble) that macOS writes next to every file on
# exFAT / FAT drives. Inside .git they look like broken branch names (e.g. refs/heads/._main)
# and can make `git push` or `git gc` fail. Run this before pushing when the repository lives
# on such a drive:
#
#   bash tools/clean_mac_metadata.sh          # list and remove them
#   bash tools/clean_mac_metadata.sh --dry    # only list them
#
# Only files that really are AppleDouble metadata (they start with the bytes 00 05 16 07) or
# are empty are removed; anything else with a "._" name is reported and kept.
set -u
cd "$(dirname "$0")/.." || exit 1
dry=0
[ "${1:-}" = "--dry" ] && dry=1
removed=0
kept=0
while IFS= read -r -d '' f; do
    sig=$(head -c 4 "$f" | od -An -tx1 | tr -d ' \n')
    if [ "$sig" = "00051607" ] || [ ! -s "$f" ]; then
        if [ $dry -eq 1 ]; then echo "would remove $f"; else rm -f "$f"; fi
        removed=$((removed + 1))
    else
        echo "kept (not macOS metadata): $f"
        kept=$((kept + 1))
    fi
done < <(find .git -name '._*' -print0)
echo "$([ $dry -eq 1 ] && echo 'would remove' || echo 'removed') $removed metadata file(s) in .git; kept $kept"
git fsck --no-dangling >/dev/null 2>&1 && echo "git fsck: ok" || echo "git fsck: problems found (run git fsck to see them)"
