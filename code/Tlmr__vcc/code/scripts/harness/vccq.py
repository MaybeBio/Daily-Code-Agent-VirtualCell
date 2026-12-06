"""Query the VCC CLI API directly: python scripts/harness/vccq.py limits | list | get ID"""
import sys, json
from vcc import api, auth
tok, _ = auth.get_stored_token("default")
ep = "https://virtualcellchallenge.org"
cmd = sys.argv[1]
if cmd == "limits":
    print(json.dumps(api.get_limits(ep, tok), indent=1))
elif cmd == "get":
    print(json.dumps(api.get_submission(ep, tok, sys.argv[2]), indent=1))
elif cmd == "list":
    print(json.dumps(api._request("GET", ep, "/api/cli/submissions", tok), indent=1)[:6000])
