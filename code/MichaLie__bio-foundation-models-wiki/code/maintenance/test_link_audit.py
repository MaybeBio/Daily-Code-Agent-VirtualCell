#!/usr/bin/env python3
"""Offline tests for the link audit's routing, waiting and verdict rules.

No test touches the network: every request function is replaced by a stub.
Run: python3 -m unittest discover -s maintenance -p "test_*.py" -v
"""
from __future__ import annotations

import os
import sys
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "maintenance"))

import audit_links  # noqa: E402
import run_maintenance  # noqa: E402


def answer(outcome: str, status: int | str = "", final_url: str = "", error: str = "") -> dict:
    result = audit_links._blank(outcome, "2026-01-01T00:00:00+00:00", error)
    result.update(http_status=status, final_url=final_url)
    return result


class Headers(dict):
    def get(self, key, default=None):  # header lookup is case-insensitive
        for name, value in self.items():
            if name.casefold() == key.casefold():
                return value
        return default


class RouteTests(unittest.TestCase):
    def test_ordinary_pages_are_untouched(self):
        for url in (
            "https://github.com/owner/repo",
            "https://www.nature.com/articles/s41586-021-03819-2",
            "https://huggingface.co/docs/hub/rate-limits",
            "https://huggingface.co/blog/some-post",
            "https://huggingface.co/owner/model/discussions/3",
            "https://www.biorxiv.org/content/early/2026/11/01/2026.10.28.762670.source.xml",
            "https://api.biorxiv.org/details/biorxiv/10.1101/2023.06.12.544594",
        ):
            self.assertEqual(audit_links.route(url), ("page", [url]), url)

    def test_hugging_face_repositories_go_to_the_data_route(self):
        base = "https://huggingface.co"
        cases = {
            f"{base}/owner/model": [f"{base}/api/models/owner/model"],
            f"{base}/owner/model?library=x#card": [f"{base}/api/models/owner/model"],
            f"{base}/datasets/owner/data": [f"{base}/api/datasets/owner/data"],
            f"{base}/spaces/owner/app": [f"{base}/api/spaces/owner/app"],
            f"{base}/collections/owner/slug-123": [f"{base}/api/collections/owner/slug-123"],
            f"{base}/papers/2209.01712": [f"{base}/api/papers/2209.01712"],
            f"{base}/owner/model/tree/main": [f"{base}/api/models/owner/model/tree/main"],
        }
        for url, expected in cases.items():
            self.assertEqual(audit_links.route(url), ("hf", expected), url)

    def test_owner_page_tries_organisation_user_then_model(self):
        kind, addresses = audit_links.route("https://huggingface.co/some-name")
        self.assertEqual(kind, "hf")
        self.assertEqual(
            [address.split("/api/")[1] for address in addresses],
            ["organizations/some-name/overview", "users/some-name/overview", "models/some-name"],
        )

    def test_file_pages_use_the_file_address(self):
        self.assertEqual(
            audit_links.route("https://huggingface.co/owner/model/blob/main/LICENSE"),
            ("hf-file", ["https://huggingface.co/owner/model/raw/main/LICENSE"]),
        )
        self.assertEqual(
            audit_links.route("https://huggingface.co/datasets/owner/data/blob/main/a/b.md"),
            ("hf-file", ["https://huggingface.co/datasets/owner/data/raw/main/a/b.md"]),
        )

    def test_existing_data_addresses_stay_as_listed(self):
        for url in (
            "https://huggingface.co/api/models/owner/model/tree/main?recursive=true",
            "https://huggingface.co/owner/model/raw/main/config.json",
            "https://api.github.com/repos/owner/repo/license",
            "https://doi.org/api/handles/10.1101/2023.06.12.544594",
        ):
            kind, addresses = audit_links.route(url)
            self.assertIn(kind, {"data", "page"}, url)
            self.assertEqual(addresses, [url])
        self.assertEqual(audit_links.route("https://api.github.com/repos/o/r")[0], "data")
        self.assertEqual(audit_links.route("https://huggingface.co/api/models/o/m")[0], "data")

    def test_preprint_pages_are_checked_by_doi(self):
        handle = "https://doi.org/api/handles/10.1101/2023.06.12.544594"
        for suffix in ("", "v1", "v2.full", "v1.full.pdf", "v3.full-text", "v1.supplementary-material"):
            url = f"https://www.biorxiv.org/content/10.1101/2023.06.12.544594{suffix}"
            self.assertEqual(audit_links.route(url), ("handle", [handle]), url)
        self.assertEqual(
            audit_links.route("https://www.medrxiv.org/content/10.64898/2026.10.28.762670v1"),
            ("handle", ["https://doi.org/api/handles/10.64898/2026.10.28.762670"]),
        )
        self.assertEqual(
            audit_links.route("https://www.biorxiv.org/content/10.1101/123456v2"),
            ("handle", ["https://doi.org/api/handles/10.1101/123456"]),
        )
        odd = "https://www.biorxiv.org/content/10.1101/2023.06.12.544594full"
        self.assertEqual(audit_links.route(odd), ("page", [odd]))

    def test_doi_links_keep_the_page_first(self):
        self.assertEqual(
            audit_links.route("https://doi.org/10.1038/s41586-021-03819-2"),
            ("doi", ["https://doi.org/api/handles/10.1038/s41586-021-03819-2"]),
        )


class RateTests(unittest.TestCase):
    def setUp(self):
        audit_links._rate_resume_at.clear()
        audit_links._rate_state.update(budget=1200.0, spent=0.0)

    def test_reads_hugging_face_and_retry_after_headers(self):
        self.assertEqual(
            audit_links.parse_rate_headers(Headers({"RateLimit": '"api";r=0;t=123'})), (0, 123.0)
        )
        self.assertEqual(audit_links.parse_rate_headers(Headers({"Retry-After": "17"})), (None, 17.0))
        self.assertEqual(audit_links.parse_rate_headers(Headers({})), (None, None))
        self.assertEqual(audit_links.parse_rate_headers(None), (None, None))

    def test_buckets(self):
        self.assertEqual(audit_links.rate_bucket("https://huggingface.co/api/models/o/m")[1], "api")
        self.assertEqual(audit_links.rate_bucket("https://huggingface.co/o/m/raw/main/f")[1], "resolvers")
        self.assertEqual(audit_links.rate_bucket("https://huggingface.co/o/m")[1], "pages")

    def test_waits_as_told_then_asks_again(self):
        replies = [
            (answer("restricted", 429), Headers({"RateLimit": '"api";r=0;t=40'}), b""),
            (answer("reachable", 200, "https://huggingface.co/api/models/o/m"), Headers({}), b"{}"),
        ]
        with mock.patch.object(audit_links, "_fetch_data_once", side_effect=replies) as once, \
                mock.patch.object(audit_links.time, "sleep") as sleep:
            result, _payload = audit_links.fetch_data("https://huggingface.co/api/models/o/m", 5)
        self.assertEqual(result["outcome"], "reachable")
        self.assertEqual(once.call_count, 2)
        self.assertTrue(sleep.called)
        self.assertGreater(sleep.call_args[0][0], 39)

    def test_gives_up_when_the_budget_is_spent(self):
        audit_links._rate_state.update(budget=10.0, spent=0.0)
        reply = (answer("restricted", 429), Headers({"RateLimit": '"api";r=0;t=300'}), b"")
        with mock.patch.object(audit_links, "_fetch_data_once", return_value=reply) as once, \
                mock.patch.object(audit_links.time, "sleep") as sleep:
            result, _payload = audit_links.fetch_data("https://huggingface.co/api/models/o/m", 5)
        self.assertEqual(result["outcome"], "restricted")
        self.assertEqual(once.call_count, 1)
        self.assertFalse(sleep.called)
        self.assertIn("rate limited", result["note"])

    def test_never_sleeps_longer_than_one_window(self):
        reply = (answer("restricted", 429), Headers({"Retry-After": "3600"}), b"")
        with mock.patch.object(audit_links, "_fetch_data_once", return_value=reply), \
                mock.patch.object(audit_links.time, "sleep") as sleep:
            result, _payload = audit_links.fetch_data("https://api.github.com/repos/o/r", 5)
        self.assertEqual(result["outcome"], "restricted")
        self.assertFalse(sleep.called)

    def test_rejected_token_falls_back_to_anonymous(self):
        calls = []

        def once(url, timeout, *, use_token=True, byte_range=False):
            calls.append(use_token)
            if use_token:
                return answer("restricted", 401), Headers({}), b""
            return answer("reachable", 200, url), Headers({}), b"{}"

        with mock.patch.dict(os.environ, {"HF_TOKEN": "not-a-real-token"}), \
                mock.patch.object(audit_links, "_fetch_data_once", side_effect=once):
            result, _payload = audit_links.fetch_data("https://huggingface.co/api/models/o/m", 5)
        self.assertEqual(calls, [True, False])
        self.assertEqual(result["outcome"], "reachable")
        self.assertIn("token was rejected", result["note"])

    def test_tokens_only_go_to_their_own_host(self):
        with mock.patch.dict(os.environ, {"HF_TOKEN": "hf-x", "GITHUB_TOKEN": "gh-y"}):
            self.assertEqual(audit_links._token_for("https://huggingface.co/api/models/o/m"), "hf-x")
            self.assertEqual(audit_links._token_for("https://api.github.com/repos/o/r"), "gh-y")
            for other in (
                "https://cas-bridge.xethub.hf.co/file", "https://github.com/o/r",
                "https://raw.githubusercontent.com/o/r/main/f", "https://doi.org/api/handles/10.1/x",
                "https://example.org/",
            ):
                self.assertEqual(audit_links._token_for(other), "", other)
        with mock.patch.dict(os.environ, {"HF_TOKEN": "", "GITHUB_TOKEN": ""}):
            self.assertEqual(audit_links._token_for("https://huggingface.co/api/models/o/m"), "")


class FetchTests(unittest.TestCase):
    def setUp(self):
        audit_links._rate_resume_at.clear()
        audit_links._rate_state.update(budget=1200.0, spent=0.0)

    def data_stub(self, table):
        def stub(url, timeout, *, byte_range=False):
            reply = table[url]
            return dict(reply[0]), reply[1]
        return stub

    def test_status_classes_are_unchanged(self):
        expected = {200: "reachable", 206: "reachable", 401: "restricted", 403: "restricted",
                    429: "restricted", 302: "restricted", 404: "missing", 410: "missing",
                    500: "http_error", 503: "http_error", 400: "http_error"}
        for status, outcome in expected.items():
            self.assertEqual(audit_links.classify_status(status), outcome, status)

    def test_moved_repository_is_reachable_and_noted(self):
        asked = "https://huggingface.co/api/models/old/model"
        table = {asked: (answer("reachable", 200, "https://huggingface.co/api/models/new/model"), b"{}")}
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.fetch("https://huggingface.co/old/model", 5)
        self.assertEqual(result["outcome"], "reachable")
        self.assertEqual(result["checked_via"], asked)
        self.assertTrue(result["note"].startswith("moved:"))
        self.assertIn("new/model", result["note"])

    def test_same_name_in_other_capitals_is_not_a_move(self):
        asked = "https://huggingface.co/api/models/owner/model"
        table = {asked: (answer("reachable", 200, "https://huggingface.co/api/models/Owner/Model"), b"{}")}
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.fetch("https://huggingface.co/owner/model", 5)
        self.assertEqual(result["note"], "")

    def test_deleted_or_private_repository_is_flagged_not_failed(self):
        asked = "https://huggingface.co/api/models/owner/gone"
        table = {asked: (answer("restricted", 401, asked, "HTTPError"), b"")}
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.fetch("https://huggingface.co/owner/gone", 5)
        self.assertEqual(result["outcome"], "restricted")
        self.assertTrue(result["note"].startswith("not public:"))

    def test_existing_hf_api_moved_repository_is_noted(self):
        url = "https://huggingface.co/api/models/old/model?blobs=true"
        table = {url: (answer("reachable", 200, "https://huggingface.co/api/models/new/model"), b"{}")}
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.fetch(url, 5)
        self.assertEqual(result["outcome"], "reachable")
        self.assertEqual(result["checked_via"], "")
        self.assertTrue(result["note"].startswith("moved:"))
        self.assertIn("new/model", result["note"])

    def test_existing_hf_api_trailing_slash_is_not_a_move(self):
        url = "https://huggingface.co/api/models/owner/model/"
        table = {url: (answer("reachable", 200, "https://huggingface.co/api/models/owner/model"), b"{}")}
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.fetch(url, 5)
        self.assertEqual(result["outcome"], "reachable")
        self.assertEqual(result["note"], "")

    def test_existing_hf_api_deleted_or_private_is_flagged(self):
        url = "https://huggingface.co/api/models/owner/gone"
        table = {url: (answer("restricted", 401, url, "HTTPError"), b"")}
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.fetch(url, 5)
        self.assertEqual(result["outcome"], "restricted")
        self.assertEqual(result["checked_via"], "")
        self.assertTrue(result["note"].startswith("not public:"))

    def test_existing_github_api_401_is_not_flagged_as_hugging_face(self):
        url = "https://api.github.com/repos/owner/private"
        table = {url: (answer("restricted", 401, url, "HTTPError"), b"")}
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.fetch(url, 5)
        self.assertEqual(result["outcome"], "restricted")
        self.assertEqual(result["note"], "")

    def test_missing_collection_is_missing(self):
        asked = "https://huggingface.co/api/collections/owner/slug"
        table = {asked: (answer("missing", 404, asked, "HTTPError"), b"")}
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.fetch("https://huggingface.co/collections/owner/slug", 5)
        self.assertEqual(result["outcome"], "missing")

    def test_unknown_owner_falls_back_to_the_page(self):
        base = "https://huggingface.co/api"
        table = {
            f"{base}/organizations/nobody/overview": (answer("missing", 404), b""),
            f"{base}/users/nobody/overview": (answer("missing", 404), b""),
            f"{base}/models/nobody": (answer("restricted", 401), b""),
        }
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)), \
                mock.patch.object(audit_links, "fetch_page", return_value=answer("missing", 404)) as page:
            result = audit_links.fetch("https://huggingface.co/nobody", 5)
        page.assert_called_once()
        self.assertEqual(result["outcome"], "missing")

    def test_preprint_with_registered_doi(self):
        handle = "https://doi.org/api/handles/10.1101/2023.06.12.544594"
        body = b'{"responseCode":1,"values":[{"type":"URL","data":{"value":"https://www.biorxiv.org/lookup/doi/10.1101/2023.06.12.544594?x=1"}}]}'
        table = {handle: (answer("reachable", 200, handle), body)}
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)), \
                mock.patch.object(audit_links, "fetch_page") as page:
            result = audit_links.fetch("https://www.biorxiv.org/content/10.1101/2023.06.12.544594v2", 5)
        page.assert_not_called()
        self.assertEqual(result["outcome"], "reachable")
        self.assertEqual(result["checked_via"], handle)
        self.assertEqual(result["final_url"], "https://www.biorxiv.org/lookup/doi/10.1101/2023.06.12.544594")
        self.assertIn("preprint page not opened", result["note"])

    def test_preprint_with_unknown_doi_is_never_called_reachable(self):
        handle = "https://doi.org/api/handles/10.1101/2099.01.01.999999"
        table = {handle: (answer("missing", 404, handle, "HTTPError"), b'{"responseCode":100}')}
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)), \
                mock.patch.object(audit_links, "fetch_page", return_value=answer("restricted", 429)):
            result = audit_links.fetch("https://www.biorxiv.org/content/10.1101/2099.01.01.999999v1", 5)
        self.assertEqual(result["outcome"], "restricted")
        self.assertIn("did not confirm the DOI (404)", result["note"])

    def test_handle_reply_of_200_without_response_code_1_is_not_positive(self):
        handle = "https://doi.org/api/handles/10.1101/2023.06.12.544594"
        table = {handle: (answer("reachable", 200, handle), b'{"messages":[{"status":"no posts found"}]}')}
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.check_handle(handle, 5)
        self.assertEqual(result["outcome"], "restricted")

    def test_doi_link_uses_the_page_when_the_publisher_answers(self):
        with mock.patch.object(audit_links, "fetch_page", return_value=answer("reachable", 200, "https://www.nature.com/x")), \
                mock.patch.object(audit_links, "fetch_data") as data:
            result = audit_links.fetch("https://doi.org/10.1038/s41586-021-03819-2", 5)
        data.assert_not_called()
        self.assertEqual(result["checked_via"], "")

    def test_doi_link_falls_back_when_the_publisher_refuses(self):
        handle = "https://doi.org/api/handles/10.1021/acs.jcim.3c01153"
        table = {handle: (answer("reachable", 200, handle), b'{"responseCode":1,"values":[]}')}
        with mock.patch.object(audit_links, "fetch_page", return_value=answer("restricted", 403)), \
                mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.fetch("https://doi.org/10.1021/acs.jcim.3c01153", 5)
        self.assertEqual(result["outcome"], "reachable")
        self.assertIn("publisher refused the page (HTTP 403)", result["note"])

    def test_dead_doi_stays_missing(self):
        with mock.patch.object(audit_links, "fetch_page", return_value=answer("missing", 404)), \
                mock.patch.object(audit_links, "fetch_data") as data:
            result = audit_links.fetch("https://doi.org/10.9999/nope", 5)
        data.assert_not_called()
        self.assertEqual(result["outcome"], "missing")

    def test_second_pass_recovers_and_keeps_the_rest(self):
        results = {
            "https://a.example/": answer("network_error", error="attempt 1: URLError; attempt 2: URLError"),
            "https://b.example/": answer("network_error", error="attempt 1: TimeoutError; attempt 2: TimeoutError"),
            "https://c.example/": answer("reachable", 200),
        }

        def again(url, timeout):
            if url.startswith("https://a."):
                return answer("reachable", 200, url)
            return answer("network_error", error="attempt 1: TimeoutError; attempt 2: TimeoutError")

        with mock.patch.object(audit_links, "fetch", side_effect=again), \
                mock.patch.object(audit_links.time, "sleep") as sleep:
            recovered = audit_links.second_pass(results, 5, 90, 4)
        sleep.assert_called_once_with(90)
        self.assertEqual(recovered, 1)
        self.assertEqual(results["https://a.example/"]["outcome"], "reachable")
        self.assertIn("answered on the second pass", results["https://a.example/"]["note"])
        self.assertEqual(results["https://b.example/"]["outcome"], "network_error")
        self.assertIn("second pass:", results["https://b.example/"]["error"])

    def test_second_pass_also_asks_again_after_a_server_failure(self):
        results = {
            "https://a.example/": answer("http_error", 503, error="HTTPError"),
            "https://b.example/": answer("http_error", 500, error="HTTPError"),
            "https://c.example/": answer("http_error", 400, error="HTTPError"),
        }

        def again(url, timeout):
            if url.startswith("https://a."):
                return answer("reachable", 200, url)
            return answer("http_error", 500, error="HTTPError")

        with mock.patch.object(audit_links, "fetch", side_effect=again) as fetch, \
                mock.patch.object(audit_links.time, "sleep"):
            recovered = audit_links.second_pass(results, 5, 90, 4)
        self.assertEqual(fetch.call_count, 2)  # the 400 is a settled answer and is not asked again
        self.assertEqual(recovered, 1)
        self.assertEqual(results["https://a.example/"]["outcome"], "reachable")
        self.assertEqual(results["https://b.example/"]["outcome"], "http_error")
        self.assertEqual(results["https://b.example/"]["error"], "HTTP 500; second pass: HTTP 500")
        self.assertEqual(results["https://c.example/"]["http_status"], 400)

    def test_gated_repository_file_counts_when_listed(self):
        raw = "https://huggingface.co/owner/model/raw/main/LICENSE"
        listing = "https://huggingface.co/api/models/owner/model/revision/main"
        table = {
            raw: (answer("restricted", 401, raw, "HTTPError"), b""),
            listing: (answer("reachable", 200, listing), b'{"gated":"auto","siblings":[{"rfilename":"README.md"},{"rfilename":"LICENSE"}]}'),
        }
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.fetch("https://huggingface.co/owner/model/blob/main/LICENSE", 5)
        self.assertEqual(result["outcome"], "reachable")
        self.assertEqual(result["checked_via"], listing)
        self.assertIn("gated repository", result["note"])

    def test_gated_repository_file_not_listed_stays_unjudged(self):
        raw = "https://huggingface.co/owner/model/raw/main/NOPE"
        listing = "https://huggingface.co/api/models/owner/model/revision/main"
        table = {
            raw: (answer("restricted", 401, raw, "HTTPError"), b""),
            listing: (answer("reachable", 200, listing), b'{"siblings":[{"rfilename":"LICENSE"},{"rfilename":"NOPE.md"}]}'),
        }
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.fetch("https://huggingface.co/owner/model/blob/main/NOPE", 5)
        self.assertEqual(result["outcome"], "restricted")
        self.assertIn("sign-in required", result["note"])

    def test_gated_repository_file_listing_handles_pretty_and_truncated_json(self):
        raw = "https://huggingface.co/owner/model/raw/main/LICENSE"
        listing = "https://huggingface.co/api/models/owner/model/revision/main"
        pretty = b'{\n  "siblings": [\n    { "rfilename": "README.md" },\n    { "rfilename": "LICENSE" }\n  ]\n}'
        table = {
            raw: (answer("restricted", 401, raw, "HTTPError"), b""),
            listing: (answer("reachable", 200, listing), pretty),
        }
        with mock.patch.object(audit_links, "fetch_data", side_effect=self.data_stub(table)):
            result = audit_links.fetch("https://huggingface.co/owner/model/blob/main/LICENSE", 5)
        self.assertEqual(result["outcome"], "reachable")
        self.assertIn("gated repository", result["note"])
        # Truncated JSON fallback still detects a listed file and rejects partial matches
        truncated = b'{"siblings": [{"rfilename": "LICENSE"}, {"rfilename": "weights.bin"'
        self.assertTrue(audit_links._file_in_hf_listing(truncated, "LICENSE"))
        self.assertFalse(audit_links._file_in_hf_listing(truncated, "LIC"))

    def test_second_pass_does_nothing_when_all_answered(self):
        with mock.patch.object(audit_links.time, "sleep") as sleep:
            self.assertEqual(audit_links.second_pass({"u": answer("reachable", 200)}, 5, 90, 4), 0)
        sleep.assert_not_called()


def row(url: str, outcome: str, note: str = "", status: str = "") -> dict:
    return {"record_name": "Record", "field": "sources[0]", "url": url, "outcome": outcome,
            "http_status": status, "error": "", "note": note}


class VerdictTests(unittest.TestCase):
    def test_gone_fails_in_every_mode(self):
        rows = [row("https://x/1", "missing", status="404"), row("https://x/2", "network_error")]
        for tolerate in (False, True):
            self.assertEqual(run_maintenance.summarize_link_rows(rows, tolerate_unanswered=tolerate)["status"], "fail")

    def test_unanswered_asks_for_review_unless_the_scheduled_job_tolerates_it(self):
        rows = [row("https://x/1", "reachable"), row("https://x/2", "network_error")]
        strict = run_maintenance.summarize_link_rows(rows)
        self.assertEqual(strict["status"], "review")
        relaxed = run_maintenance.summarize_link_rows(rows, tolerate_unanswered=True)
        self.assertEqual(relaxed["status"], "pass")
        self.assertTrue(relaxed["unanswered_tolerated"])
        self.assertEqual(len(relaxed["attention"]["unanswered"]), 1)

    def test_server_failure_is_treated_like_no_answer(self):
        rows = [row("https://x/1", "http_error", status="503")]
        self.assertEqual(run_maintenance.summarize_link_rows(rows)["status"], "review")
        relaxed = run_maintenance.summarize_link_rows(rows, tolerate_unanswered=True)
        self.assertEqual(relaxed["status"], "pass")
        self.assertEqual(len(relaxed["attention"]["unanswered"]), 1)

    def test_other_error_answers_always_ask_for_review(self):
        rows = [row("https://x/1", "http_error", status="400"), row("https://x/2", "network_error")]
        summary = run_maintenance.summarize_link_rows(rows, tolerate_unanswered=True)
        self.assertEqual(summary["status"], "review")
        self.assertEqual(len(summary["attention"]["server_error"]), 1)

    def test_restricted_never_changes_the_verdict(self):
        rows = [row("https://x/1", "restricted", status="403"), row("https://x/2", "reachable")]
        summary = run_maintenance.summarize_link_rows(rows)
        self.assertEqual(summary["status"], "pass")
        self.assertEqual(run_maintenance.attention_markdown("p", summary), "")

    def test_notes_reach_the_issue_text_without_turning_red(self):
        rows = [
            row("https://huggingface.co/old/m", "reachable", "moved: data route forwarded to https://huggingface.co/api/models/new/m"),
            row("https://huggingface.co/old/m", "reachable", "moved: data route forwarded to https://huggingface.co/api/models/new/m"),
            row("https://huggingface.co/o/gone", "restricted", "not public: Hugging Face answers 401 for a repository that was deleted or made private"),
            row("https://www.biorxiv.org/content/10.1101/1v1", "restricted", "doi.org handle service did not confirm the DOI (404)"),
        ]
        summary = run_maintenance.summarize_link_rows(rows)
        self.assertEqual(summary["status"], "pass")
        self.assertEqual(len(summary["attention"]["moved"]), 1)  # one line per address, not per occurrence
        text = run_maintenance.attention_markdown("foundation-models", summary)
        self.assertIn("Moved on Hugging Face", text)
        self.assertIn("No longer public on Hugging Face", text)
        self.assertIn("DOI not found at doi.org", text)

    def test_release_mode_refuses_the_tolerance_flag(self):
        with mock.patch.object(sys, "argv", ["run_maintenance.py", "--mode", "release", "--tolerate-unanswered"]), \
                mock.patch.object(sys, "stderr"):
            with self.assertRaises(SystemExit) as caught:
                run_maintenance.main()
        self.assertEqual(caught.exception.code, 2)


if __name__ == "__main__":
    unittest.main()
