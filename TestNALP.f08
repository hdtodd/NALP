! Program to test the NALP function that computes the
! Normalized Associated Legendre Polynomial of
! argument x, degree l, and order m
Program TestNALP
    implicit none
    real theta, plm
    real, parameter :: eps = 1.0E-15     ! Threshold for 'equality'
    integer :: l=4, m
    integer i
    real NALP, fact, PlmNorm
    real p4(0:4)         ! To be explicitlycomputed from Wikipedia eqns
    integer, parameter :: NumTests=7     ! Number of theta values to test
    real :: TestData(NumTests) = [-1.0, -0.6, 0.0, 1.0/3.0, 0.25, 0.5, 1.0]
    logical :: Agreed=.TRUE., AllAgreed=.TRUE.
    
    ! Function to compute normalization factor
    PlmNorm(l,m) = sqrt( (2*l+1)*fact(l-m) / (2*fact(l+m)) )

    print "(/,A)", "Testing NALP() for explicit calculation of a single Normalized Associated Legendre Polynomial"
    print "(A)", "  by comparing results from NALP() with explicit formulas for l=4"

    do i=1,NumTests
        theta = TestData(i)
        write (*, "(/, 2x, A, f6.3)", advance='no') "Testing for theta = ", theta
        ! Explicit equations from Wikipedia
        p4(0) = PlmNorm(4,0)*(35*theta**4 - 30*theta**2 + 3)/8.0
        p4(1) = PlmNorm(4,1)*2.5*(7*theta**3 - 3*theta)*sqrt(1-theta**2)
        p4(2) = PlmNorm(4,2)*7.5*(7*theta**2 - 1)*(1-theta**2)
        p4(3) = PlmNorm(4,3)*105.0*theta*sqrt((1-theta**2)**3)
        p4(4) = PlmNorm(4,4)*105.0*(1-theta**2)**2

        Agreed = .TRUE.
        do m = 0,l
            plm = NALP(theta,l,m)
            if (abs(plm-p4(m)) > eps) then
                write (*,"(/,'%NALP: P4', i1, '(', f5.2, ') does not match explicit formula')") m, theta
                write (*,"(4x, es24.15, ' vs explicit ', es24.15)") plm, p4(m)
                Agreed = .FALSE.
                end if
            end do !m
        if (Agreed) then
            write (*,"(A)") " ... succeeded"
        else
            write (*,"(A)") " ... FAILED"
            end if
        AllAgreed = AllAgreed .AND. Agreed
        end do ! i

        if (AllAgreed) then
            write (*, "(//, 'All tests passed')")
        else
            write (*, "(//, 'At least one test failed')")
            end if
    stop
    
end Program TestNALP
