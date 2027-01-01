!>@brief Defines the sizes and COMMON blocks of mathematical constants used by Diatomic
!   Part of libAEMI: Library for Analytical Evaluation of Multi-center Integrals
!   'include' code to set sizes for shared constant data arrays and 
!   to allocate their storage in COMMON.
!   Referenced by BLDTABS, which populates the tables, and by any
!   routine that then needs to access integer square roots,
!   factorials, double factorials, or binomial coefficients.
!	
!   HDTodd, April, 2016; 2026.09 updated to .f08 
!
   integer, parameter :: SRMAX=200, DFNLIM=-50, DFPLIM=100, FACLIM=100, MAXBNC=110
   real SR, FACT, DF, BINOM
   
   COMMON /SRDATA/SR(0:SRMAX)
   COMMON /DPFACT/FACT(0:FACLIM)
   COMMON /DBLFAC/DF(DFNLIM:DFPLIM)
   COMMON /BNMBLK/BINOM(0:MAXBNC,0:MAXBNC)
