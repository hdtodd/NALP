!>@brief NALP(theta,l,m): compute the Normalized Associated Legendre Polynomial
!>@details
!  Compute the Normalized Associated Legendre Polynomial
!    of argument theta, degree l, and order m and return its
!    value as the value of function NALP(theta,l,m) <br>
!  Requires factorial, binomial coefficient, and
!    generalized binomial coefficient functions (appended to
!    this file).
!>@note Confusing notations: this uses the Abramowitz & Stegun definition, which is (-1)**m times the Wikipedia definition.  
!@author hdtodd@gmail.com, 2026.11.15

real function NALP(theta,l,m)
    implicit none
    real theta
    integer l,m
    real thetaf, s, PlmNorm, fact, binom, GenBinCo
    integer k

    ! Function to compute normalization factor
    PlmNorm(l,m) = sqrt( (2*l+1)*fact(l-m) / (2*fact(l+m)) )

    s = 0.0
    thetaf = 1.0
    do k = m,l
        !  Sum over only terms in which (l-k) is even
        if ( mod(l-k, 2) == 0) s = s + fact(k)/fact(k-m) * thetaf * binom(l,k) * GenBinCo((l+k-1)/2.0, l)
        !  But always compute the x**(k-m) factor
        thetaf = thetaf * theta
        end do !k
    NALP = PlmNorm(l,m) * s * 2**l * sqrt( (1 -theta*theta)**m ) 
    return
end function NALP
    
! Compute the factorial of a non-negative integer
real function fact(n)
    integer n, i

    if (n < 0) stop "?Fact() doesn't handle negative arguments"
    fact = 1.0
    if (n == 0 .or. n == 1) return
    do i = 2,n
       fact = i*fact
       end do
    return
end function fact

! Compute the binomial coefficient (n over k)
real function binom(n,k)
    integer n, k
    real fact

    if (n<0 .or. k<0 .or. k>n) then
        write (*,"('?binom: invalid parameters n=', i3, ', k=', i3)") n, k
        stop
        end if
    binom = fact(n)/fact(k)/fact(n-k)
    return
end function binom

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
