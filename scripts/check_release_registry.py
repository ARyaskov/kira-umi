"""Check the tagged version in Cargo's sparse index before Trusted Publishing."""

import json
import os
import re
from urllib.request import Request, urlopen


def published(version):
    request = Request(
        "https://index.crates.io/ki/ra/kira-umi",
        headers={"User-Agent": "kira-umi release (https://github.com/ARyaskov/kira-umi)"},
    )
    with urlopen(request, timeout=15) as response:
        if response.status != 200:
            raise ValueError(f"Unexpected index HTTP status {response.status}")
        # Read the entire file so a short Content-Length transfer raises IncompleteRead.
        entries = [json.loads(line) for line in response.read().splitlines()]

    # A missing package or incomplete response cannot establish version absence.
    if not entries or any(
        not isinstance(entry, dict)
        or entry.get("name") != "kira-umi"
        or not isinstance(entry.get("vers"), str)
        or not entry["vers"]
        or not isinstance(entry.get("yanked"), bool)
        for entry in entries
    ):
        raise ValueError("Invalid crates.io index for kira-umi")
    return any(entry["vers"] == version for entry in entries)


def main():
    tag = os.environ["GITHUB_REF_NAME"]
    if not re.fullmatch(r"v[0-9]+\.[0-9]+\.[0-9]+", tag):
        raise ValueError("Expected a vMAJOR.MINOR.PATCH release tag")
    exists = published(tag[1:])
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as output:
        print(f"exists={str(exists).lower()}", file=output)


if __name__ == "__main__":
    main()
