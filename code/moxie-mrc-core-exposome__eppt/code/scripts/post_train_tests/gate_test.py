import argparse
import torch


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Inspect ctrl_mlp weights and gate head biases in a phase2 checkpoint."
    )
    parser.add_argument("checkpoint", nargs="?", default="path/to/phase2.pt")
    args = parser.parse_args()

    s = torch.load(
        args.checkpoint,
        weights_only=True,
    )
    w = s["decoder.ctrl_mlp.2.weight"]  # output layer of ctrl_mlp
    print(
        "ctrl_mlp out max|w| =", w.abs().max().item()
    )  # EXACTLY 0.0 ⇒ ctrl never hit forward
    print(
        "gate bias min/max =",
        s["decoder.gate_heads.default.bias"].min().item(),
        s["decoder.gate_heads.default.bias"].max().item(),
    )  # all == -2.0 ⇒ gate never trained


if __name__ == "__main__":
    main()
