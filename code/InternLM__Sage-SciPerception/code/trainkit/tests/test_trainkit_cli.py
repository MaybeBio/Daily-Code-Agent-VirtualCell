import subprocess


def test_console_entry_help() -> None:
    result = subprocess.run(["scip-train", "--help"], check=True, capture_output=True, text=True)
    assert "usage: scip-train" in result.stdout
    assert "Train scientific projectors." in result.stdout
