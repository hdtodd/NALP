# FORTRAN 08 Function to Compute Normalized Associated Legendre Polynomials

## Description

`NALP(theta,l,m)` computes and returns as a `real` the value of the *Normalized* Associated Legendre Polynomial of argument `theta`, degree `l`, and order `m`, where |`theta`| $\le$ 1.0 ; `l` $\ge$ 0 ; 0 $\le$ `m` $\le$ `l` .   See references A&S or Wikipedia, cited below, for details about Associated Legendre Polynomials.

The values returned by `NALP` are *normalized*, so that $\int_{-1}^{+1} P_\ell^m(\theta) P_k^m(\theta) d \theta = \delta_{\ell,k}$ .

## Use

```
real NALP, theta, plm
integer l, m
...
call bldtabs   ! call just once
...
plm = NALP(theta,l,m)
```
where `l>=0`, `0<=m<=l`, and `|theta|<=1.0`.


`NALP` computes just one functional value per invocation.  If you need a table of Associated Legendre Polynomials of various `l` and `m` values for a particular value of `theta`, use `TabNALP` instead. 

## Algorithm

Computational methods, relations to other mathematical functions, and history of Legendre Polynomials are given in A&S, referenced below.  

This function, `NALP`, uses the explicit formula from Wikipedia to compute an individual $P_\ell^m(\theta)$:<br>
&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;
$P_\ell^m(\theta) = N_\ell^m(-1)^m 2^\ell (1-\theta^2)^{m/2} \sum_{k=m}^l \frac{k!}{(k-m)!} \theta^{k-m} \binom{l}{k} \binom{(l+k-1)/2}{l}$
<br>
where only terms with $(l-k)$ even are included (non-zero).<br> <br>
$\binom{\alpha}{k}$  is the generalized binomial coefficient, where $\alpha$ may be any real number:<br>
&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;
$\binom{\alpha}{k} = \frac{\alpha^k}{k!}= \frac{\alpha(\alpha-1)(\alpha-2)...(\alpha-k+1)}{k!}$
<br>
<br>
$N_\ell^m$ is the normalization factor for $P_\ell^m$, <br>
&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;
$N_\ell^m = \sqrt{\frac{(2\ell+1)(\ell-m)!}{2(\ell+m)!}}$ <br>
so that $\int_{-1}^1 P_k^m(x) P_\ell^m(x) dx = \delta_{k,\ell}$.

## Testing

This repository includes a testing program, `TestNALP`, and a `Makefile` to compile and link that testing program with `NALP` and `bldtabs` to validate `NALP`.  The testing program compares the results from the `NALP` function with the results from explicit formulas for $P_4^m(\theta)$ for several values of $\theta$ to verify that the `NALP` results match the explicit values.  (The explicit formulas are from A&S, reference below.)

To compile and test `NALP`, simply

```
make
./TestNALP
```

## References

1.  ("A&S") Abramowitz, Milton and Stegun, Irene Ann, eds., *Handbook of Mathematical Functions with Formulas, Graphs, and Mathematical Tables*, [June 1964; sixth printing November 1967]. Chapter 5. Applied Mathematics Series. Vol. 55 Washington D.C.; New York: United States Department of Commerce, National Bureau of Standards; Dover Publications.
2.  *Associated Legendre Polynomials*, [Wikipedia](https://en.wikipedia.org/wiki/Associated_Legendre_polynomials)
3.  *Generalized Binomial Coefficients*, [Wikipedia](https://en.wikipedia.org/wiki/Binomial_coefficient#Generalization_and_connection_to_the_binomial_series)


## Release History

| Version | Date       | Changes |
|---------|------------|---------|
| V1.0    | 2026.11.14 | First version, developed to test TabNALP |

## Author
Written by H. David Todd, hdtodd@gmail.com, 2026.11.14
