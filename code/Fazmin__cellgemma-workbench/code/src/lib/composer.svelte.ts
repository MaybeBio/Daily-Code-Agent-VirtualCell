import type { GenParams, PertSpec } from "./api";
import { EXAMPLE_DRUG } from "./pert";

class Composer {
  dataset = $state("tahoe");
  controlId = $state<number | null>(null);
  spec = $state<PertSpec>(structuredClone(EXAMPLE_DRUG));
  replicates = $state(1);
  seed = $state<string>("");
  maxTokens = $state(8192);
  /** the run shown next to the composer */
  currentRun = $state<number | null>(null);

  params(defaults: GenParams): GenParams {
    const seed = this.seed.trim() === "" ? null : Number.parseInt(this.seed, 10);
    return {
      ...defaults,
      replicates: this.replicates,
      max_tokens: this.maxTokens,
      seed: Number.isFinite(seed) ? (seed as number) : null,
    };
  }

  load(dataset: string, controlId: number, spec: PertSpec, p: GenParams) {
    this.dataset = dataset;
    this.controlId = controlId;
    // `spec` may be a reactive proxy (structuredClone throws on proxies): copy plain data.
    this.spec = JSON.parse(JSON.stringify(spec)) as PertSpec;
    this.replicates = p.replicates;
    this.maxTokens = p.max_tokens;
    this.seed = "";
  }
}

export const composer = new Composer();
