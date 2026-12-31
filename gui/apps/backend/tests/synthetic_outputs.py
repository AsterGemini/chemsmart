from pathlib import Path

SYNTHETIC_WATER_ATOMS = (
    ("O", 0.000000, 0.000000, 0.000000),
    ("H", 0.760000, 0.580000, 0.000000),
    ("H", -0.760000, 0.580000, 0.000000),
)
SYNTHETIC_WATER_ATOMS_FRAME_2 = (
    ("O", 0.000000, 0.000000, 0.010000),
    ("H", 0.760000, 0.580000, 0.000000),
    ("H", -0.760000, 0.580000, 0.000000),
)
SYNTHETIC_FREQUENCIES = (1600.0, 3600.0, 3700.0)
SYNTHETIC_IR_INTENSITIES = (70.0, 5.0, 40.0)


def write_synthetic_gaussian_log(path: Path) -> Path:
    path.write_text(_gaussian_log_text(), encoding="utf-8")
    return path


def write_synthetic_orca_output(path: Path) -> Path:
    path.write_text(_orca_output_text(), encoding="utf-8")
    return path


def write_synthetic_xtb_directory(folder: Path) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    output_path = folder / "water.out"
    output_path.write_text(_xtb_output_text(), encoding="utf-8")
    (folder / "charges").write_text("0.0\n0.0\n0.0\n", encoding="utf-8")
    (folder / "energy").write_text(
        "$energy\n     1    -5.07054444346    -5.07054444346    -5.07054444346\n$end\n",
        encoding="utf-8",
    )
    (folder / "xtbopt.xyz").write_text(
        "3\nsynthetic water\n"
        "O 0.000000 0.000000 0.000000\n"
        "H 0.760000 0.580000 0.000000\n"
        "H -0.760000 0.580000 0.000000\n",
        encoding="utf-8",
    )
    (folder / "xtbopt.log").write_text(
        "3\nframe 1\n"
        "O 0.000000 0.000000 0.020000\n"
        "H 0.760000 0.580000 0.000000\n"
        "H -0.760000 0.580000 0.000000\n"
        "3\nframe 2\n"
        "O 0.000000 0.000000 0.000000\n"
        "H 0.760000 0.580000 0.000000\n"
        "H -0.760000 0.580000 0.000000\n",
        encoding="utf-8",
    )
    return output_path


def _gaussian_orientation_block(
    atoms: tuple[tuple[str, float, float, float], ...],
) -> str:
    atomic_numbers = {"O": 8, "H": 1}
    lines = [
        " Standard orientation:",
        " ---------------------------------------------------------------------",
        " Center     Atomic      Atomic             Coordinates (Angstroms)",
        " Number     Number       Type             X           Y           Z",
        " ---------------------------------------------------------------------",
    ]
    for index, (element, x, y, z) in enumerate(atoms, start=1):
        lines.append(
            f" {index:6d} {atomic_numbers[element]:10d}           0"
            f" {x:12.6f} {y:12.6f} {z:12.6f}"
        )
    lines.append(
        " ---------------------------------------------------------------------"
    )
    return "\n".join(lines)


def _gaussian_log_text() -> str:
    frequency_line = " ".join(f"{value:16.4f}" for value in SYNTHETIC_FREQUENCIES)
    intensity_line = " ".join(
        f"{value:16.4f}" for value in SYNTHETIC_IR_INTENSITIES
    )
    return "\n".join(
        [
            "Entering Gaussian System",
            " Gaussian, Inc.",
            " Synthetic parser fixture for CHEMSMART GUI tests.",
            " This file is not a real Gaussian calculation output.",
            " # opt freq b3lyp/6-31g",
            "",
            " Symbolic Z-matrix:",
            " Charge =  0 Multiplicity = 1",
            " O                     0.00000   0.00000   0.02000",
            " H                     0.76000   0.58000   0.00000",
            " H                    -0.76000   0.58000   0.00000",
            "",
            _gaussian_orientation_block(SYNTHETIC_WATER_ATOMS_FRAME_2),
            " SCF Done:  E(RB3LYP) =  -76.3900000000     A.U. after    1 cycles",
            _gaussian_orientation_block(SYNTHETIC_WATER_ATOMS),
            " SCF Done:  E(RB3LYP) =  -76.4000000000     A.U. after    1 cycles",
            f" Frequencies -- {frequency_line}",
            " Red. masses --           1.0800           1.0400           1.0800",
            " Frc consts  --           1.6000           8.0000           8.2000",
            f" IR Inten    -- {intensity_line}",
            " Rotational symmetry number  2",
            " Thermochemistry",
            " Normal termination of Gaussian 16",
            "",
        ]
    )


def _orca_coordinate_block(
    atoms: tuple[tuple[str, float, float, float], ...],
) -> str:
    lines = [
        "CARTESIAN COORDINATES (ANGSTROEM)",
        "---------------------------------",
    ]
    for element, x, y, z in atoms:
        lines.append(f"  {element:<2} {x:12.6f} {y:12.6f} {z:12.6f}")
    lines.append("")
    return "\n".join(lines)


def _orca_output_text() -> str:
    frequency_lines = [
        "VIBRATIONAL FREQUENCIES",
        "-----------------------",
        "",
        "   0:         0.00 cm**-1",
        "   1:         0.00 cm**-1",
        "   2:         0.00 cm**-1",
        "   3:         0.00 cm**-1",
        "   4:         0.00 cm**-1",
        "   5:         0.00 cm**-1",
        "   6:      1600.00 cm**-1",
        "   7:      3600.00 cm**-1",
        "   8:      3700.00 cm**-1",
        "",
        "IR SPECTRUM",
        "-----------",
        "",
        " Mode   freq       eps      Int      T**2         TX        TY        TZ",
        "       cm**-1   L/(mol*cm) km/mol    a.u.",
        "------------------------------------------------------------------------",
        "  6:   1600.00   0.001000   70.00  0.001000  0.001000  0.000000  0.000000",
        "  7:   3600.00   0.000100    5.00  0.000100  0.000100  0.000000  0.000000",
        "  8:   3700.00   0.000800   40.00  0.000800  0.000800  0.000000  0.000000",
        "",
    ]
    return "\n".join(
        [
            "                                 * O   R   C   A *",
            "Your ORCA version",
            "Synthetic parser fixture for CHEMSMART GUI tests.",
            "This file is not a real ORCA calculation output.",
            "|  1> ! Opt Freq b3lyp def2-SVP",
            "Total Charge           Charge          ....    0",
            "Multiplicity           Mult            ....    1",
            _orca_coordinate_block(SYNTHETIC_WATER_ATOMS_FRAME_2),
            "FINAL SINGLE POINT ENERGY     -76.390000000000",
            _orca_coordinate_block(SYNTHETIC_WATER_ATOMS),
            "FINAL SINGLE POINT ENERGY     -76.400000000000",
            *frequency_lines,
            "****ORCA TERMINATED NORMALLY****",
            "",
        ]
    )


def _xtb_output_text() -> str:
    return "\n".join(
        [
            "           -----------------------------------------------------------",
            "          |                    x T B                                  |",
            "           -----------------------------------------------------------",
            " xtb version 6.0.0 synthetic fixture",
            " program call: xtb water.xyz --ohess",
            "          ...................................................",
            "          :                      SETUP                      :",
            "          ...................................................",
            "          :  net charge                                   0 :",
            "          :  unpaired electrons                           0 :",
            "",
            "          | TOTAL ENERGY              -5.070544443460 Eh   |",
            " normal termination of xtb",
            "   * finished run",
            "",
        ]
    )
