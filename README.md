# Random Collatz iteration

Verification programs for *Harmonic functions and descent for the random 3x ± 1 iteration*  
Dong Zhang, Tianjin University · [Release v1.0.0](https://github.com/DongZhang1905/random-collatz-verification/releases/tag/v1.0.0)

The four final programs in the table below reproduce the finite results in Supplementary Appendix B. The other five test finite instances of proof identities. Theorems A–D have analytic proofs. These programs do not decide whether every starting point is absorbed almost surely.

## Reproduce the calculations

The logged run used 64-bit Python 3.13.1 and NumPy 2.1.3. Use a fresh environment and allow at least 1 GB of available memory. The driver runs the checks sequentially in separate processes. Keep assertions enabled. After installation the programs need no external data, network connection or model calls.

~~~sh
python -m pip install -r requirements.txt
python replay.py --quick
python replay.py
~~~

The quick run executes the first five tests. A successful full run ends with 'All selected checks passed.' Compare the results with verification.txt. SHA256SUMS.txt lists every distributed file except itself, using LF line endings. To verify the downloaded release contents on systems with GNU coreutils, run 'sha256sum -c SHA256SUMS.txt' in the extracted directory.

## Programs

| Program under checks/ | Purpose |
| --- | --- |
| althofer-IX-check.py | Section 5. Rational comparison paths and numerical margins. |
| althofer-VII-check.py | Section 3. Offset separation and endpoint progressions. |
| althofer-VIII-check.py | Section 4. Word identities, conditional moments and finite binomial differences. |
| althofer-checks.py | Sections 5 and 6 and Supplementary Appendix C. Branch identities, likelihood ratios, boundary lifts and constants. |
| article-check.py | Additional checks on thresholds, exceptional neighborhoods, unimodality affine identities and the exponent in Proposition B.3. |
| althofer23.py | Supplementary Appendix B. Base drift certificate at depth 23 and cost 3420. |
| althofer-depth.py | Supplementary Appendix B. Second base table and extension to depths 76 and 82. |
| althofer-reverse.py | Supplementary Appendix B. All unit lifts modulo 3^13 and the small-input corrections. |
| althofer-finite.py | Supplementary Appendix B. Upper bounds at 320 odd-to-odd steps, cutoff 2^23, upward rounding with denominator 2^62. |

## Reverse paths

The reverse-path certificate uses σ = 47/50 and λ = 1001/1000. Each retained reverse step multiplies the current state by less than 2^15. A path from a fixed state y to [N,4N) therefore needs at least ceil(log₂(N/y)/15) steps. Keeping the corresponding geometric factor in the path sum gives θ = σ + log₂(λ)/15. The script article-check.py checks 0.9400961316 < θ < 0.9400961317 by rational bounds for the logarithms. The reverse certificate itself still uses σ.

OpenAI Codex assisted with code development and the verification workflow.
