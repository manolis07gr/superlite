# D22SCoNi: the stratified Ibn twin with Ni, Ti and Cr

D22SCo (Fe group split 55 % Fe / 45 % Co) with the metals the twin had left
out: Ni at 11.2 % of the Fe group above the outer-shell value (the 56Ni-rich
Fe/He shell, the ratio of the uniform twin's published composition) and 5.7 %
(solar Ni/Fe) of the outer-shell value, taken from Fe; Ti 2.4e-5 and Cr 1.1e-4
everywhere (as the uniform twin), taken from He. Ti II-III, Cr II-III and
Ni II-IV NLTE atoms.

Run here from the converged no-Ni state (output.nltex_state of SCo2 with the
new elements added by Tools/nltex_state_add_element.py), 10 iterations, 2^18
packets. Formal solution (single shot) over CMFGEN's pwr2e42_he4p0_CDS_3e15:

| band (A)     | no Ni | with Ni |
|--------------|-------|---------|
| 1000-1500    | 6.07  | 3.86    |
| 1500-2000    | 2.60  | 2.30    |
| 2000-2700    | 1.63  | 1.46    |
| 2700-2900    | 1.71  | 1.33    |
| 2900-4000    | 0.89  | 0.92    |
| 4000-5500    | 0.84  | 0.87    |
| 5500-7000    | 1.00  | 1.01    |
| 7000-8000    | 0.96  | 0.99    |
| 8000-9500    | 0.80  | 0.82    |
| 9500-12000   | 1.10  | 1.07    |
| 12000-25000  | 1.07  | 1.04    |
| total        | 1.01  | 1.00    |

A test with the Co confined to the Fe/He shell and the outer shell all Fe (no Ni)
made the UV brighter (Monte Carlo 1500 A: 2.1 -> 2.4 of CMFGEN): the Co II/III
lines of the outer shell absorb more in the UV than Fe III there.
