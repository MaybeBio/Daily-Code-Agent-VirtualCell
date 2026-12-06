import { invoke } from "@tauri-apps/api/core";

/** Read a user-chosen text file (path comes from the open dialog). */
export function readTextFile(path: string): Promise<string> {
  return invoke<string>("read_text_file", { path });
}
