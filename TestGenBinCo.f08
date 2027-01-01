!>@brief TestGenBinCo: test the function for Generalized Binomial Coefficients
program TestGenBinCo
    implicit none
    real alpha, result, GenBinCo
    integer k
    
    print "(/,A)", "Testing the GenBinCo function"

    alpha = 3.5
    k = 4
    result = GenBinCo(alpha, 4)
    print "('GenBinCo(', f5.2, ' over ', i2, ') = ', es14.6)", alpha, k, result
    alpha = 2.5
    k = 4
    result = GenBinCo(alpha, 4)
    print "('GenBinCo(', f5.2, ' over ', i2, ') = ', es14.6)", alpha, k, result

    
end program TestGenBinCo

!  Generalized Binomial Coefficient, (alpha over k): GenBinCo(alpha,k)
!  Defined as [alpha*(alpha-1)*(alpha -2)...(alpha-k+1)]/k!
real function GenBinCo(alpha, k)
    implicit none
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
