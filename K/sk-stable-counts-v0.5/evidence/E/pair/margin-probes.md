# Positive margin subfamilies at energy .75

[수치만] A positive margin and a small reduction of the field variance change the computed hard-pair profile. For $b=.093$ and allowed variance $.4999$, the single rate is $.00284910$. Every one of 506 positive overlap samples had negative excess. The competing interior peak near $.77956$ was below the product by $.0000390773$. This is a subfamily of the original zero-margin hard count; the evidence here is a scan. [Selected parameters and independent evaluations](rescue-selected.csv) · [All fixed-overlap samples](rescue-selected-curves.csv)

| $b$ | Variance cap | Single rate | Competing overlap | Competing excess | Zero-overlap second derivative |
|---:|---:|---:|---:|---:|---:|
| .093 | .4999 | .00284910 | .779560 | −.00003908 | −.00009998 |
| .0975 | .4990 | .00199510 | .780952 | −.00018063 | −.00099767 |
| .100 | .4990 | .00168007 | .778080 | −.00028377 | −.00099767 |
| .100 | .4975 | .00119075 | .788788 | −.00020455 | −.00248543 |
| .105 | .4985 | .00087990 | .775715 | −.00046558 | −.00149475 |

[수치만] At $b=0$, reducing the variance alone from $.500$ to $.470$ increased the largest sampled excess from $.0039881$ to $.0091957$. The one-state rate dropped from $.0125887$ to $.00040074$. At $b=.08,V=.50$ the interior peak was still positive, about $.0004970$. A search over the competing stationary peak in $.66<q<.88$ gave a zero at $b\simeq.092050$ for variance $.4999$, and $b\simeq.095232$ for variance $.4975$. This local crossing is a numerical quantity. [Contact search](rescue-contact.csv) · [Coarse checks](rescue-candidates.csv)

[수치만] The coarse sweep used 208 combinations. Of these, 74 had positive single exponent and received an overlap sweep. The seven refined cases used 506 strictly positive overlaps from $.0002$ through $.9995$. Separate optimizations on $.66<q<.88$ located the competing local peak and direct conditional integration in $I,C$ reproduced its value in each case. The Hamming bound becomes negative once $H((1-|q|)/2)$ is less than the single exponent. Its estimated threshold for the displayed $.100,.4975$ choice is $.99976279$. A rigorous result for all interior overlaps would also require controlling the intervals between sampled overlaps. [Coarse curves](rescue-curves.csv)

[수치만] The same two-shift and two-tilt equations as the zero-margin calculation apply after writing $h=b+y$. Evaluating the block normalizer uses
$$J_b(a,\rho,l,g)=J_0(a-b,\rho,l+2bg,g)+2(lb+gb^2).$$
The marginal moments of $h$ are reconstructed from those of $y$. Both the local optimization and the reported curvature use the variance cap for this subfamily. From this directory run rescue.py and rescue_refine.py with Python, NumPy and SciPy, using the -B option. rescue.py writes the coarse candidate and curve tables, and rescue_refine.py writes the stationary contact, selected parameter, and refined curve tables.
