// Builds the wasm engine for Node (CommonJS) and for browsers/bundlers (ESM).
import { execFileSync } from "node:child_process";
import { rmSync } from "node:fs";

for (const [target, dir] of [["nodejs", "pkg-node"], ["web", "pkg-web"]]) {
  execFileSync("wasm-pack", ["build", "--release", "--target", target, "--out-dir", dir], { stdio: "inherit" });
  // wasm-pack writes a .gitignore with "*" that would keep the files out of the npm package.
  rmSync(`${dir}/.gitignore`, { force: true });
}
