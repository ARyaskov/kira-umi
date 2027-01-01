"""Release gate regressions for the kira-umi sparse index."""

from io import BytesIO
import os
from pathlib import Path
import runpy
import tempfile
import unittest
from unittest.mock import patch
from urllib.error import HTTPError


ROOT = Path(__file__).resolve().parents[1]
INDEX = "https://index.crates.io/ki/ra/kira-umi"
PUBLISHED = b'{"name":"kira-umi","vers":"0.1.0","yanked":false}\n'


class ReleaseRegistryTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.output = Path(directory.name) / "output"

    def check_release(self, response, tag="v0.1.0", status=200):
        def fetch(request, *, timeout):
            self.assertEqual(request.full_url, INDEX)
            self.assertIn("github.com/ARyaskov/kira-umi", request.get_header("User-agent"))
            self.assertGreater(timeout, 0)
            if isinstance(response, Exception):
                raise response
            stream = BytesIO(response)
            stream.status = status
            return stream

        env = {"GITHUB_REF_NAME": tag, "GITHUB_OUTPUT": str(self.output)}
        with patch.dict(os.environ, env), patch("urllib.request.urlopen", side_effect=fetch):
            runpy.run_path(str(ROOT / "scripts/check_release_registry.py"), run_name="__main__")

    def test_workflow_uses_index_before_authentication_and_publication(self):
        workflow = (ROOT / ".github/workflows/release.yml").read_text()
        job = workflow.split("\n  crates-io:", 1)[1].split("\n  github-release:", 1)[0]
        self.assertNotIn("crates.io/api/", job)
        self.assertIn("id: crate\n        run: python3 scripts/check_release_registry.py", job)
        self.assertEqual(job.count("if: steps.crate.outputs.exists == 'false'"), 2)

    def test_published_version_skips_upload_even_with_newer_versions(self):
        self.check_release(PUBLISHED + PUBLISHED.replace(b"0.1.0", b"0.1.1"))
        self.assertEqual(self.output.read_text(), "exists=true\n")

    def test_only_exact_version_matches(self):
        self.check_release(PUBLISHED.replace(b"0.1.0", b"0.1.0-beta.1"))
        self.assertEqual(self.output.read_text(), "exists=false\n")

    def test_yanked_version_is_still_immutable(self):
        self.check_release(PUBLISHED.replace(b"false", b"true"))
        self.assertEqual(self.output.read_text(), "exists=true\n")

    def test_invalid_tag_cannot_authorize_publication(self):
        with self.assertRaises(ValueError):
            self.check_release(PUBLISHED, "main")
        self.assertFalse(self.output.exists())

    def test_http_errors_never_authorize_publication(self):
        for code in (403, 404, 429, 503):
            with self.subTest(code=code):
                with self.assertRaises(HTTPError):
                    self.check_release(HTTPError(INDEX, code, "Registry error", {}, None))
                self.assertFalse(self.output.exists())

    def test_invalid_index_never_authorizes_publication(self):
        for data in (
            b"",
            b"<html>",
            b"{}",
            PUBLISHED + b"truncated",
            PUBLISHED.replace(b"kira-umi", b"other"),
            PUBLISHED.replace(b'"0.1.0"', b"null"),
        ):
            with self.subTest(data=data):
                with self.assertRaises(ValueError):
                    self.check_release(data)
                self.assertFalse(self.output.exists())

    def test_partial_index_and_timeout_cannot_confirm_absence(self):
        with self.assertRaises(ValueError):
            self.check_release(PUBLISHED, "v0.1.1", status=206)
        with self.assertRaises(TimeoutError):
            self.check_release(TimeoutError(), "v0.1.1")
        self.assertFalse(self.output.exists())
