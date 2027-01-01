!>@file
!>@brief Build tables of constants used by Diatomic
!>@ingroup libAEMI
!>@details
!>BldTabs creates tables of constants used by various
!>modules of Diatomic.  The tables are made available
!>in labeled COMMON blocks for modules that need them.
!>
!>Tables
!>======
!>

subroutine BldTabs
    include 'tables08.inc'
    SAVE
!
!   Subroutine called to populate frequently-used tables.
!   Called only once; subsequent calls are ignored.C

    LOGICAL BeenHere /.FALSE./

!   Only build these tables once
    IF (BeenHere) RETURN
    BeenHere = .TRUE.

!>1. Table of square roots in /SRDATA/
    do I=0,SRMAX
        SR(I)=SQRT(REAL(I))
        end do

!>2. Table of factorials in /DPFACT/
    FACT(0)=1.0
    DO I=1,FACLIM
        FACT(I)=REAL(I)*FACT(I-1)
        end do

!>3. Table of double factorials in /DBLFAC/
    DF(0)=1.0
    DF(1)=1.0
    DO I=2,DFPLIM
        DF(I)=REAL(I)*DF(I-2)
        end do

!>4. Table of negative double factorials also in /DBLFAC/
    DF(-1) = 1.0
    DF(-2) = 0.0
    DO I=-3,DFNLIM,-1
        DF(I) = DF(I+2)/REAL(I+2)
        end do

!>5. Table of binomial coefficients in /BNMBLK/
!   Tabulate binomial coefficients (n k) = n!/k!/(n-k)!
!   Calculation of the binomial coefficients by use of Pascals triangle
!   The binomial coefficient N over M is stored in BINOM(N,M)
!   See Abramowitz & Stegun, Eq 3.1.5 & Eq 3.1.4!
!   Adapted from the original routine written by Edward Hayes, Johns Hopkins U, ~1968.
!
    DO I=0,MAXBNC
        BINOM(I,0) = 1.0
        BINOM(I,I) = 1.0
        end do
    DO I=2,MAXBNC
        DO J = 1,I-1
            BINOM(I,J) = BINOM(I-1,J-1) + BINOM(I-1,J)
            end do !j
        end do !i
    return
!>@author H. D. Todd, Department of Chemistry, The Johns Hopkins University, 1969
end subroutine BLDTABS
