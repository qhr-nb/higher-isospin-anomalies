# Mixed gravitational anomalies and charged fermion masses at higher weak isospin

[Read the manuscript (PDF)](anomalies.pdf) · [LaTeX source](anomalies.tex) · [Reproduction notes](REPRODUCING.txt)

Anonymous research manuscript, 2026-12-21.

The paper studies how quantized hypercharges, mixed gravitational anomaly cancellation and charged fermion masses constrain a one-family gauge theory with higher weak isospin. For weak multiplet dimension $q \ge 3$, the paired charge assignments lie on a family of elliptic curves independent of the number of colors.

Four non-Abelian singlets suffice to cancel a nonzero mixed anomaly in this setting. Giving all charged fermions a mass generally requires $q+1$ singlets. The paper characterizes the exceptions and lists them through $q=50$.

## Reproduce the results

| Result | Script | Reference output |
| --- | --- | --- |
| Table 1 and the triplet height coefficient | [PARI/GP 2.17.4](anomaly_ranks.gp) | [ranks.txt](ranks.txt) |
| Table 2 and exact charge checks | [Python 3.9+](check_spectra.py) | [spectra.txt](spectra.txt) |

Run these commands from the repository root.

```sh
gp -fq anomaly_ranks.gp
python check_spectra.py
tectonic anomalies.tex
```

The Python calculations use only the standard library. The bibliography is included in the LaTeX source.

