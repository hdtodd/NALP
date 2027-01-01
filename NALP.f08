!>@brief NALP(x,l,m): compute the Normalized Associated Legendre Polynomial
!>@details
!  Compute the Normalized Associated Legendre Polynomial
!    of argument x, degree l, and order m and return its
!    value as the value of function NALP(x,l,m) <br>
!  Requires factorial and binomial coefficient constants
!    defined in `tables08.inc` and previously created by
!    `bldtabs.f08`.<br>
!  Also requires function GenBinCo(alpha,k) to compute the
!    Generalized Binomial Coefficient.
!>@note Confusing notations: this uses the Abramowitz & Stegun definition, which is (-1)**m times the Wikipedia definition.  
!@author hdtodd@gmail.com, 2026.11.15
real function NALP(x,l,m)
    implicit none
    include 'tables08.inc'
    real x
    integer l,m
    real xf, s, PlmNorm
    integer k

    ! Function to compute normalization factor
    PlmNorm(l,m) = sqrt( (2*l+1)*fact(l-m) / (2*fact(l+m)) )

    s = 0.0
    xf = 1.0
    do k = m,l
        !  Sum over only terms in which (l-k) is even
        if ( mod(l-k, 2) == 0) s = s + fact(k)/fact(k-m) * xf * binom(l,k) * GenBinCo((l+k-1)/2.0, l)
        !  But always compute the x**(k-m) factor
        xf = xf * x
        end do !k
    NALP = PlmNorm(l,m) * s * 2**l * sqrt( (1 -x*x)**m ) 
    return

contains
    
    !  Generalized Binomial Coefficient, (alpha over k): GenBinCo(alpha,k)
    !  Defined as [alpha*(alpha-1)*(alpha -2)...(alpha-k+1)]/k!
    real function GenBinCo(alpha, k)
        real alpha, p, f
        integer k, i

        if (k <= 0) stop "Generalized Binomial Coefficient undefined for k<=0"
        p = 1.0
        f = 1.0
        do i = 1, k
            f = f * i
            p = p * (alpha - i + 1)
            end do !i
        GenBinCo = p/f
        return
    end function GenBinCo
    
end function NALP

