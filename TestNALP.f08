! Program to test the NALP function that computes the
! Normalized Associated Legendre Polynomial of
! argument x, degree l, and order m
Program TestNALP
    implicit none
    include 'tables08.inc'
    real theta, plm
    integer l,m
    real NALP, PlmNorm
    real p4(0:4)         ! Explicitly-computed from Wikipedia eqns

    ! Function to compute normalization factor
    PlmNorm(l,m) = sqrt( (2*l+1)*fact(l-m) / (2*fact(l+m)) )

!   Call bldtabs just once to compute the tables of constants in block common
    call bldtabs
    print "(/,A)", "Testing NALP() for explicit calculation of a single Normalized Associated Legendre Polynomial"
    print "(A)", "  by comparing results from NALP() with explicit formulas for degree l=4"

    theta = -1.0
    l = 4
    do while (theta <= 1.0)
        print "(/,A, f6.2)", "Testing for theta = ", theta
        ! Ethetaplicit equations from Wikipedia
        p4(0) = PlmNorm(4,0)*(35*theta**4 - 30*theta**2 + 3)/8.0
        p4(1) = PlmNorm(4,1)*2.5*(7*theta**3 - 3*theta)*sqrt(1-theta**2)
        p4(2) = PlmNorm(4,2)*7.5*(7*theta**2 - 1)*(1-theta**2)
        p4(3) = PlmNorm(4,3)*105.0*theta*sqrt((1-theta**2)**3)
        p4(4) = PlmNorm(4,4)*105.0*(1-theta**2)**2

        do m = 0,l
            plm = NALP(theta,l,m)
            print "('   NALP P[',f6.2,',',i2,',',i2,'] =  ',  es22.14)", theta,l,m,plm
            print "('        Explicit formula = ', es22.14)", p4(m)
            end do !m
        theta = theta + 0.5
        end do ! while theta
    stop
    
end Program TestNALP
