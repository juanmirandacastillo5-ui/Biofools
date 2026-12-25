"""Herramientas de secuencias: limpieza, complementaria inversa, traducción y búsqueda de ORF."""

from __future__ import annotations

import re
from dataclasses import dataclass

from Bio.Data import CodonTable
from Bio.Seq import Seq

IUPAC_DNA = set("ACGTRYSWKMBDHVN")
GENETIC_CODES = {
    1: "Estándar (núcleo eucariota)",
    11: "Bacteriano, arqueas y plastos (cianobacterias)",
    4: "Mitocondria de mohos y protozoos / Mycoplasma",
    2: "Mitocondria de vertebrados",
}


def clean_sequence(text: str, allow_iupac: bool = True) -> str:
    """Limpia texto pegado: acepta FASTA, espacios, números y saltos de línea.

    Convierte a mayúsculas y U → T. Lanza ValueError si quedan caracteres no válidos.
    Si hay varios registros FASTA se usa solo el primero.
    """
    lines = text.strip().splitlines()
    seq_lines, started = [], False
    for line in lines:
        if line.startswith(">"):
            if started:
                break
            started = True
            continue
        seq_lines.append(line)
    raw = "".join(seq_lines)
    raw = re.sub(r"[\s\d]", "", raw).upper().replace("U", "T")
    alphabet = IUPAC_DNA if allow_iupac else set("ACGT")
    bad = sorted(set(raw) - alphabet)
    if bad:
        raise ValueError(f"Caracteres no válidos en la secuencia: {', '.join(bad)}")
    if not raw:
        raise ValueError("La secuencia está vacía.")
    return raw


def reverse_complement(seq: str) -> str:
    return str(Seq(seq).reverse_complement())


def complement(seq: str) -> str:
    return str(Seq(seq).complement())


def gc_content(seq: str) -> float:
    """Porcentaje de G+C sobre las bases inequívocas (A, C, G, T)."""
    acgt = [b for b in seq if b in "ACGT"]
    if not acgt:
        return 0.0
    return 100.0 * sum(b in "GC" for b in acgt) / len(acgt)


def translate(seq: str, frame: int = 1, table: int = 1) -> str:
    """Traduce un marco de lectura (1, 2 o 3) de la hebra directa. `*` marca los codones de parada."""
    if frame not in (1, 2, 3):
        raise ValueError("El marco debe ser 1, 2 o 3.")
    sub = seq[frame - 1 :]
    sub = sub[: len(sub) - len(sub) % 3]
    return str(Seq(sub).translate(table=table))


def translate_six_frames(seq: str, table: int = 1) -> dict[str, str]:
    rc = reverse_complement(seq)
    out = {}
    for f in (1, 2, 3):
        out[f"+{f}"] = translate(seq, f, table)
    for f in (1, 2, 3):
        out[f"-{f}"] = translate(rc, f, table)
    return out


@dataclass
class ORF:
    strand: str  # "+" o "-"
    frame: int  # 1..3 (relativo a la hebra en la que se lee)
    start: int  # posición 1-based, siempre en coordenadas de la hebra directa
    end: int  # 1-based, inclusive, incluye el codón de parada
    length_aa: int
    start_codon: str
    protein: str  # sin el * final

    @property
    def length_nt(self) -> int:
        return self.end - self.start + 1


def find_orfs(
    seq: str,
    min_aa: int = 50,
    table: int = 11,
    use_table_starts: bool = False,
    both_strands: bool = True,
) -> list[ORF]:
    """Busca ORFs completos (inicio … codón de parada) en las hebras indicadas.

    - Por defecto solo ATG como codón de inicio; con `use_table_starts=True` se usan
      todos los inicios de la tabla genética (p. ej. GTG y TTG en la tabla 11).
    - Para cada codón de parada se devuelve el ORF más largo (primer inicio en marco).
    - ORFs sin codón de parada (cortados por el final de la secuencia) no se incluyen.
    - Las coordenadas de la hebra "-" se dan respecto a la hebra directa.
    """
    ct = CodonTable.unambiguous_dna_by_id[table]
    stops = set(ct.stop_codons)
    starts = set(ct.start_codons) if use_table_starts else {"ATG"}
    L = len(seq)
    strands = [("+", seq)] + ([("-", reverse_complement(seq))] if both_strands else [])
    orfs: list[ORF] = []

    for strand, s in strands:
        for frame in (0, 1, 2):
            start_idx = None
            for pos in range(frame, len(s) - 2, 3):
                codon = s[pos : pos + 3]
                if start_idx is None and codon in starts:
                    start_idx = pos
                elif start_idx is not None and codon in stops:
                    end_idx = pos + 3  # exclusivo
                    coding = s[start_idx:pos]
                    aa_len = len(coding) // 3
                    if aa_len >= min_aa:
                        protein = str(Seq(coding).translate(table=table))
                        # el primer codón se traduce siempre como M, sea cual sea el inicio
                        protein = "M" + protein[1:]
                        if strand == "+":
                            g_start, g_end = start_idx + 1, end_idx
                        else:
                            g_start, g_end = L - end_idx + 1, L - start_idx
                        orfs.append(
                            ORF(strand, frame + 1, g_start, g_end, aa_len, s[start_idx : start_idx + 3], protein)
                        )
                    start_idx = None
    orfs.sort(key=lambda o: o.length_aa, reverse=True)
    return orfs
