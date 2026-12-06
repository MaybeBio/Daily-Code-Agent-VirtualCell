# Contributing to CellGemma Workbench

Thanks for helping. Bug reports, fixes, new features, documentation and test results from
other GPUs are all welcome.

## Ways to help

- **Report a bug.** Open an issue with what you did, what you expected, what happened, your
  GPU and driver version, and the engine log (Settings → Engine → Logs).
- **Suggest a feature.** Open an issue describing the research task it would help with.
- **Test on other hardware.** Results on AMD/Intel GPUs (Vulkan build) or smaller NVIDIA cards
  are especially useful.
- **Send a pull request.** For anything larger than a small fix, open an issue first so we can
  agree on the approach.

## Set up a development environment

You need Windows 10 or 11 (64-bit), [Rust](https://rustup.rs) (stable, MSVC toolchain),
[Node.js 22](https://nodejs.org) and [pnpm 10](https://pnpm.io). WebView2 ships with Windows 11.

```powershell
pnpm install
pnpm tauri dev
```

The first launch opens the installer, which downloads the engine and the model (about 16 GB).

## Run the checks

```powershell
pnpm check                         # Svelte and TypeScript
cd src-tauri
cargo test --release               # Rust unit tests
```

Some tests need the CellGemma support files and skip themselves when the files are missing:

- `decoder_golden` compares the Rust decoder with the PyTorch reference. It looks for the files
  in `models/hf/cellgemma-e4b` (or the folder named by `CELLGEMMA_ASSETS`).
- `convert::tests::header_matches_reference` and the ignored
  `convert_full_matches_reference_sha256` compare the native converter with the reference GGUF in
  `models/gguf`. Run `scripts/convert-cellgemma.ps1` once to create both folders.

## Scientific correctness

CellGemma's accuracy depends on details that are easy to break. If you change any of these,
keep the existing tests passing and explain the change in your pull request:

- the prompt template and preamble (`src-tauri/src/cellgemma/prompt.rs`), which must match the
  model card word for word;
- expression preprocessing and ranking (`cellgemma/preprocess.rs`);
- output parsing and the `ExpressionDecoder` port (`cellgemma/mod.rs`, `cellgemma/decoder.rs`);
- sampling parameters (`engine.rs`, `settings.rs`);
- the GGUF converter and its recipe (`convert.rs`, `resources/cellgemma-e4b.recipe.json`).

`scripts/PARITY.md` records how each piece was validated. If you update the pinned model revision
or llama.cpp build, regenerate the recipe with `scripts/make_recipe.py` and repeat the checks.

## Pull requests

1. Fork the repository and create a branch for your change.
2. Keep each pull request focused on one change.
3. Run `pnpm check` and `cargo test --release`, and format Rust code with `cargo fmt`.
4. Describe what you changed and how you tested it. Include screenshots for interface changes.

Match the style of the surrounding code: Svelte 5 runes in the interface, small typed commands in
`src-tauri/src/commands.rs`, and plain-language text in the interface.

## Make a release

GitHub Actions builds the Windows installer and attaches it to a release
(`.github/workflows/release.yml`).

1. Set the new version in all three of `package.json`, `src-tauri/Cargo.toml` and
   `src-tauri/tauri.conf.json`, then commit and push to `main`.
2. Tag the commit and push the tag:

   ```powershell
   git tag v0.2.0
   git push origin v0.2.0
   ```

   Or open the **Actions** tab, choose **Release** and press **Run workflow**.
3. After about 30 minutes a draft release appears under **Releases** with
   `CellGemma-Workbench_0.2.0_x64-setup.exe`. Download it, check that it installs and starts,
   then press **Publish release**.

The workflow runs the usual checks first, and stops if the tag and the three version numbers
don't match.

## Contributors

Add yourself to the Contributors section of `README.md` in your first pull request.

## License

By contributing, you agree that your contributions are licensed under the Apache License 2.0,
the same license as the project.
