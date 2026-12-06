import os
import shutil
import argparse
import pandas as pd
from tqdm import tqdm


SUBDIRS = ["st", "st_vocab_filter"]


def decide_action(src_path, dst_path):
    src_exists = os.path.exists(src_path)
    dst_exists = os.path.exists(dst_path)

    if not src_exists:
        if dst_exists:
            return "skip", "already at destination"
        return "missing", "not preprocessed yet"

    if not dst_exists:
        return "transfer", ""

    if os.path.getsize(src_path) == os.path.getsize(dst_path):
        return "skip", "destination matches source"
    return "transfer", "destination incomplete, overwriting"


def transfer(src_path, dst_path, copy=False, dry_run=False):
    if dry_run:
        return
    if copy:
        shutil.copy2(src_path, dst_path)
    else:
        shutil.move(src_path, dst_path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--meta", default="./pt_dataset/full_meta.xlsx")
    parser.add_argument("--sheet", default="Sheet1")
    parser.add_argument("--src_root", default="./pt_dataset")
    parser.add_argument("--dst_root", default="./ft_dataset")
    parser.add_argument("--split", default="ft", help="value of the `train` column to move")
    parser.add_argument("--copy", action="store_true", help="copy instead of move")
    parser.add_argument("--dry_run", action="store_true", help="report only, touch nothing")
    args = parser.parse_args()

    df = pd.read_excel(args.meta, sheet_name=args.sheet)
    ft_files = [f"{name}.h5ad" for name in df.loc[df["train"] == args.split, "file"].astype(str)]
    print(f"train == '{args.split}': {len(ft_files)} files")

    summary = {}
    for sub in SUBDIRS:
        src_dir = os.path.join(args.src_root, sub)
        dst_dir = os.path.join(args.dst_root, sub)
        if not args.dry_run:
            os.makedirs(dst_dir, exist_ok=True)

        counts = {"transfer": 0, "skip": 0, "missing": 0}
        missing = []
        for fname in tqdm(ft_files, desc=sub):
            src_path = os.path.join(src_dir, fname)
            dst_path = os.path.join(dst_dir, fname)

            action, reason = decide_action(src_path, dst_path)
            counts[action] += 1
            if action == "transfer":
                transfer(src_path, dst_path, copy=args.copy, dry_run=args.dry_run)
            elif action == "missing":
                missing.append((fname, reason))

        summary[sub] = counts
        print(f"[{sub}] moved={counts['transfer']} skipped={counts['skip']} missing={counts['missing']}")
        for fname, reason in missing[:10]:
            print(f"- {fname}: {reason}")
        if len(missing) > 10:
            print(f"and {len(missing) - 10} more")

    verb = "would transfer" if args.dry_run else ("copied" if args.copy else "moved")
    total = sum(c["transfer"] for c in summary.values())
    print(f"\n[done] {verb} {total} files into {args.dst_root}")


if __name__ == "__main__":
    main()
