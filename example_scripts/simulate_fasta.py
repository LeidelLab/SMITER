#!/usr/bin/env python
"""Simulate an LC-MS/MS run of the tryptic peptides of a FASTA file.

Usage:
    python simulate_fasta.py PROTEINS.fasta OUTPUT.mzML [--evidences EV.csv]

Every protein is digested with trypsin (no missed cleavages). A random 40 % of
the peptides with 10-30 residues are simulated, with random abundances and
charge states and random retention times over the gradient.

With --evidences (a CSV with the columns "Sequence", "Modifications" and
"Retention Time (s)", e.g. from a search engine), DeepLC is calibrated on it and
predicts the retention times instead. This needs DeepLC: pip install deeplc
"""
import time

import click
from chemical_composition import ChemicalComposition
from loguru import logger
from numpy.random import default_rng
from pyteomics import fasta, parser

import smiter


def predict_retention_times(peptides, evidences):
    """Calibrate DeepLC on `evidences` and predict RTs (seconds) for `peptides`."""
    import deeplc  # optional dependency
    import pandas as pd

    ev = pd.read_csv(evidences)
    train_df = pd.DataFrame(
        {
            "seq": ev["Sequence"],
            "modifications": ev["Modifications"].fillna(""),
            "tr": ev["Retention Time (s)"],
        }
    )
    dlc = deeplc.DeepLC()
    logger.info(f"Calibrate DeepLC on {evidences}")
    dlc.calibrate_preds(seq_df=train_df)
    pred_df = pd.DataFrame({"seq": peptides, "modifications": ""})
    return dlc.make_preds(seq_df=pred_df)


@click.command()
@click.argument("fasta_file", type=click.Path(exists=True, dir_okay=False))
@click.argument("output_mzml", type=click.Path(dir_okay=False))
@click.option(
    "--evidences",
    type=click.Path(exists=True, dir_okay=False),
    help="CSV with observed retention times to calibrate DeepLC on.",
)
@click.option(
    "--gradient-length",
    default=120,
    show_default=True,
    help="Gradient length in minutes.",
)
@click.option("--seed", default=42, show_default=True, help="Random seed.")
def main(fasta_file, output_mzml, evidences, gradient_length, seed):
    rng = default_rng(seed)
    gradient_seconds = gradient_length * 60
    cc = ChemicalComposition()
    peak_props = {}

    start = time.time()
    logger.info(f"Digest {fasta_file} and calculate peak properties")
    with fasta.read(fasta_file) as proteins:
        for _description, sequence in proteins:
            abundance = rng.uniform(1e4, 1e6)
            for peptide in parser.cleave(
                sequence, parser.expasy_rules["trypsin"], missed_cleavages=0
            ):
                if not 10 <= len(peptide) <= 30 or peptide in peak_props:
                    continue
                if rng.random() < 0.6:
                    continue
                try:
                    cc.use(sequence=peptide)
                except Exception:
                    # non-standard amino acids (X, B, Z, ...)
                    continue
                peak_props[peptide] = {
                    "chemical_formula": f"+{cc.hill_notation_unimod()}",
                    "trivial_name": peptide,
                    "charge": int(rng.choice([2, 3, 4], p=[0.6, 0.3, 0.1])),
                    "scan_start_time": rng.uniform(0, gradient_seconds),
                    "peak_width": rng.uniform(0.3, 0.5),
                    "peak_function": "gauss_tail",
                    "peak_params": {"sigma": 2},
                    "peak_scaling_factor": rng.normal(
                        loc=rng.uniform(abundance, 2 * abundance), scale=1
                    ),
                }
    logger.info(f"Simulate {len(peak_props)} peptides")

    if evidences is not None:
        rts = predict_retention_times(list(peak_props), evidences)
        for peptide, rt in zip(peak_props, rts):
            peak_props[peptide]["scan_start_time"] = rt
    logger.info(f"Peak properties ready after {time.time() - start:.1f} seconds")

    mzml_params = {
        "gradient_length": gradient_seconds,
        "ms_rt_diff": 0.001 * 60,
        "min_intensity": 0,
    }
    smiter.synthetic_mzml.write_mzml(
        output_mzml,
        peak_props,
        smiter.fragmentation_functions.PeptideFragmentorPyteomics(),
        smiter.noise_functions.JamssNoiseInjector(),
        mzml_params,
    )
    logger.info(f"Wrote {output_mzml}")


if __name__ == "__main__":
    main()
