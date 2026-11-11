"""primer3-py thermodynamics under a given set of reaction conditions.

Every structure is reported two ways: the melting temperature of the structure
(primer3's own *_TH criteria, used for hard filtering) and its free energy at
37 C in kcal/mol (the usual reporting convention, used for warnings).  Results
are memoised because the same primer meets many partners.
"""

from __future__ import annotations

from functools import lru_cache

import primer3


class Thermo:
    def __init__(self, conditions: dict, temp_c: float = 37.0):
        self.kw = dict(
            mv_conc=float(conditions["mv_mM"]),
            dv_conc=float(conditions["dv_mM"]),
            dntp_conc=float(conditions["dntp_mM"]),
            dna_conc=float(conditions["oligo_nM"]),
        )
        self.temp_c = temp_c
        self.tm = lru_cache(maxsize=None)(self._tm)
        self.hairpin = lru_cache(maxsize=None)(self._hairpin)
        self.dimer = lru_cache(maxsize=None)(self._dimer)
        self.dimer_3p = lru_cache(maxsize=None)(self._dimer_3p)

    def primer3_args(self) -> dict:
        return {
            "PRIMER_SALT_MONOVALENT": self.kw["mv_conc"],
            "PRIMER_SALT_DIVALENT": self.kw["dv_conc"],
            "PRIMER_DNTP_CONC": self.kw["dntp_conc"],
            "PRIMER_DNA_CONC": self.kw["dna_conc"],
        }

    def _tm(self, seq: str) -> float:
        return primer3.calc_tm(seq, **self.kw)

    @staticmethod
    def _res(r) -> tuple[float, float]:
        if not r.structure_found:
            return 0.0, 0.0
        return round(r.tm, 1), round(r.dg / 1000.0, 2)

    def _hairpin(self, seq: str) -> tuple[float, float]:
        return self._res(primer3.calc_hairpin(seq, temp_c=self.temp_c, **self.kw))

    def _dimer(self, a: str, b: str) -> tuple[float, float]:
        """Most stable duplex between a and b anywhere (a == b gives the self-dimer)."""
        return self._res(primer3.calc_heterodimer(a, b, temp_c=self.temp_c, **self.kw))

    def _dimer_3p(self, a: str, b: str) -> tuple[float, float]:
        """Most stable duplex that pairs the 3' end of a or of b, i.e. one polymerase can extend.

        primer3's end-stability alignment anchors seq1's 3' terminus, so both
        orientations are tried and the more stable kept.
        """
        r1 = self._res(primer3.calc_end_stability(a, b, temp_c=self.temp_c, **self.kw))
        if a == b:
            return r1
        r2 = self._res(primer3.calc_end_stability(b, a, temp_c=self.temp_c, **self.kw))
        return min(r1, r2, key=lambda x: x[1])

    def pair(self, a: str, b: str) -> dict:
        """Symmetric-key access so (a, b) and (b, a) share one cache entry."""
        x, y = sorted((a, b))
        tm_any, dg_any = self.dimer(x, y)
        tm_3p, dg_3p = self.dimer_3p(x, y)
        return {"tm": tm_any, "dg": dg_any, "tm_3p": tm_3p, "dg_3p": dg_3p}
