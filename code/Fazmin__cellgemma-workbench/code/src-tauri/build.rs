fn main() {
    // tauri-build only re-runs when tauri.conf.json changes, so a new icon set would
    // otherwise leave the old icon embedded in the exe. Re-run when any icon changes.
    println!("cargo:rerun-if-changed=icons");
    tauri_build::build()
}
