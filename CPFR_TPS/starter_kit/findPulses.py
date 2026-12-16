"""Calcola il numero di impulsi necessario per la copertura DVH.

Di default stampa SOLO il numero di impulsi su stdout, in modo che
    pulses=$(python3 compute_pulses.py DVH.txt 20.25 95)
contenga unicamente il numero.

Con --verbose il riepilogo (dose al volume richiesto, dose prescritta,
numero di impulsi, dose stimata) viene stampato su stderr: resta visibile
sul terminale ma non viene catturato da $(...).
"""

import argparse
import sys

import numpy as np


def main():
    parser = argparse.ArgumentParser(
        description="Calcola impulsi per copertura DVH"
    )
    parser.add_argument("input_file", help="file path")
    parser.add_argument("preD", type=float, help="Prescription dose (Gy)")
    parser.add_argument("preV", type=float, help="Prescription volume (%)")
    parser.add_argument(
        "--preD_percent",
        type=float,
        default=100.0,
        help="Percentage of prescribed dose"
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Print the summary (dose at volume, prescribed dose, pulses, "
             "estimated dose) on stderr; stdout still contains only the number of pulses"
    )

    args = parser.parse_args()

    data = np.loadtxt(args.input_file, comments="#")

    dose_cgy = np.asarray(data[:, 0], dtype=float)
    volume = np.asarray(data[:, 1], dtype=float)

    # Ordina la DVH per volume decrescente
    order = np.argsort(volume)[::-1]
    volume = volume[order]
    dose_cgy = dose_cgy[order]

    # Controllo che il volume richiesto sia raggiungibile
    if not (volume.min() <= args.preV <= volume.max()):
        raise ValueError(
            f"Volume richiesto {args.preV}% fuori dal range "
            f"della DVH ({volume.min():.3f}-{volume.max():.3f}%)."
        )

    # Interpolazione della dose corrispondente al volume richiesto
    targetDose = np.interp(
        args.preV,
        volume[::-1],
        dose_cgy[::-1]
    )

    # Dose richiesta in cGy
    required_dose_cgy = (
        100.0 * args.preD * args.preD_percent / 100.0
    )

    # Numero di impulsi arrotondato per eccesso
    pulses = int(np.ceil(required_dose_cgy / targetDose))

    # Dose stimata al volume richiesto
    estimated_dose = pulses * targetDose

    if args.verbose:
        print(f"Dose al volume richiesto: {targetDose:.3f} cGy", file=sys.stderr)
        print(f"Dose prescritta: {required_dose_cgy:.3f} cGy", file=sys.stderr)
        print(f"Numero di impulsi: {pulses}", file=sys.stderr)
        print(f"Dose stimata: {estimated_dose:.3f} cGy", file=sys.stderr)

    # Unica riga su stdout
    print(pulses)


if __name__ == "__main__":
    main()
