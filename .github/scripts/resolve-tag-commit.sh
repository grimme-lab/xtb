#!/usr/bin/env bash
# Print the commit a tag of $GITHUB_REPOSITORY currently points to, as seen by
# the GitHub API (not the local checkout).  Lightweight tags point to the commit
# directly; annotated tags are peeled until a commit is reached.
#
# Usage: resolve-tag-commit.sh <tag>
set -euo pipefail

if [ "$#" -ne 1 ]; then
   echo "Usage: $0 <tag>" >&2
   exit 2
fi

read -r type sha < <(gh api "repos/$GITHUB_REPOSITORY/git/ref/tags/$1" \
   --jq '.object.type + " " + .object.sha')
while [ "$type" = "tag" ]; do
   read -r type sha < <(gh api "repos/$GITHUB_REPOSITORY/git/tags/$sha" \
      --jq '.object.type + " " + .object.sha')
done
if [ "$type" != "commit" ]; then
   echo "Tag $1 points to a $type, not a commit" >&2
   exit 1
fi
echo "$sha"
