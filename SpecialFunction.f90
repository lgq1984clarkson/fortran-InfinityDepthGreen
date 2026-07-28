module special_function_module
    
    use MODEL_CONSTANT_PARAMTERS
    
    
implicit none

type SPECIAL_FUNCITON_TYPE
 
integer  ::   NUMBER_TERM = 100000
integer  ::   NEWTON_ITERATION_NUMBER = 150
real(8)  ::   EPS_ERROR  =  1.0E-20
real(8)  ::   EPS_ERROR_NEWTON  =  1.0E-15
real(8)  ::   GAMA_CONSTANT = 0.57721566490153286060651209008240D0
real(8)  ::   STEP_SIZE = 0.00050D0   !----THIS PARAMETER IS IMPORTANT FOR THE ACCURACY----------!

contains
procedure   ::  StruveH0, StruveH1
procedure   ::  BesselY0, BesselY1
procedure   ::  BesselJ0, BesselJ1
procedure   ::  BesselK0, BesselK1
procedure   ::  I0_SERIES, I1_SERIES
procedure   ::  K1E_LARGE, K0E_LARGE,K0E_LARGE_INTEGRAL,K1E_LARGE_INTEGRAL
procedure   ::   DISPERSION_SOLUTION,DISPERSION_SOLUTION_MODIFY,DISPERSION_SOLUTION_MODIFYNEW

procedure   :: EXPONENT_INTEGRAL_E0,EXPONENT_INTEGRAL_E0_MODIFY
procedure   ::  BesselJ0Complex, BesselJ1Complex,besselComplex_J0J1_miller,bessel_jn_asymp
 
    
end type SPECIAL_FUNCITON_TYPE

    contains
    
   
 subroutine besselComplex_J0J1_miller(THIS, Y_INPUT, J0_OUTPUT, J1_OUTPUT )
    implicit none
     Class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
    complex*16, intent(in)  :: Y_INPUT
    complex*16, intent(out) :: J0_OUTPUT, J1_OUTPUT

    integer :: INDEX, nmax
    complex*16, allocatable :: J(:)
    complex*16 :: norm
    real(8) :: MAGNITUDE

    MAGNITUDE = abs(Y_INPUT)

    ! Choose sufficiently large backward order
    nmax = int( MAGNITUDE ) + 60
    
    if (nmax < 80) nmax = 80

    allocate(J(0:nmax+1))

    ! Arbitrary starting values
    J(nmax+1) = cmplx(0.0d0, 0.0d0  )
    J(nmax)   = cmplx(1.0d0, 0.0d0 )

    ! Backward Miller recurrence:
    ! J_{n-1}(z) = 2n/z * J_n(z) - J_{n+1}(z)
    do INDEX = nmax, 1, -1
        J(INDEX-1) = (2.0d0*REAL(INDEX)/Y_INPUT )*J(INDEX) - J(INDEX+1)
    end do

    ! Normalize using:
    ! J0 + 2 J2 + 2 J4 + ... = 1
    norm = J(0)

    do INDEX = 2, nmax, 2
        norm = norm + 2.0d0*J(INDEX)
    end do

    J = J / norm

    J0_OUTPUT   = J(0)
    J1_OUTPUT = J(1)

    deallocate(J)

end subroutine besselComplex_J0J1_miller
   
    
    
subroutine BesselJ0( THIS, Y_INPUT, Y_OUTPUT )
implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
real(8), INTENT(in)  ::   Y_INPUT
real(8), intent( out)   ::   Y_OUTPUT
 
! --- Local variables -------------------------------------
	REAL( 8 ) 	::	    yy,y2,f0,theta0			
	REAL( 8 ) 	::	    P0,P1,P2,P3,P4,P5,P6
	REAL( 8 ) 	::	    R0,R1,R2,R3,R4,R5
	REAL( 8 ) 	::      S1,S2,S3,S4,S5
    
    
	data	P0,P1,P2,P3,P4,P5,P6		&
		/	+0.999999999D0,	-2.249999879D0,	+1.265623060D0,	&
			-0.316394552D0,	+0.044460948D0,	-0.003954479D0,	&
			+0.000212950D0	/
    
	data	R0,R1,R2,R3,R4,R5			&
		/	+0.79788454D0,	-0.00553897D0,	+0.00099336D0,	&
			-0.00044346D0,	+0.00020445D0,	-0.00004959D0	/
    
	data	S1,S2,S3,S4,S5				&
		/	-0.04166592D0,	+0.00239399D0,	-0.00073984D0,	&
			+0.00031099D0,	-0.00007605D0	/

Y_OUTPUT = 0.0D0

	if(Y_INPUT <= 3.0D0) then
        
		yy	=	(Y_INPUT/3.0D0)**2
		Y_OUTPUT	=	 P0+(P1+(P2+(P3+(P4+(P5+P6*yy)*yy)*yy)*yy)*yy)*yy
        
	else
		yy	=	3.0D0/Y_INPUT
		y2	=	yy**2
        
		f0			=	R0+(R1+(R2+(R3+(R4+R5*y2)*y2)*y2)*y2)*y2

		theta0		=	 Y_INPUT	-	0.25D0*PROGRAM_CONSTANT%PI_CONSTANT		&
						+(S1+(S2+(S3+(S4+S5*y2)*y2)*y2)*y2)*yy

		Y_OUTPUT	=	f0*dcos(theta0)/dsqrt(Y_INPUT)
        
        
	end if

end subroutine BesselJ0

subroutine BesselJ0Complex( THIS, Y_INPUT, Y_OUTPUT )
implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
complex*16, INTENT(in)     ::   Y_INPUT
complex*16, INTENT( out)   ::   Y_OUTPUT
 
!----------------------LOCAL VALUE---------------------------!
complex*16 ::  TERM_TEMP,phase,sqrt_term,Y1_OUTPUT
integer :: mIndex
 
  real(8)  ::  MAGNITUDE
  
  MAGNITUDE = ABS(Y_INPUT)
    
if( MAGNITUDE<= 15.0d0 )then
  

    Y_OUTPUT   =  CMPLX(1.0D0,0.0D0)
    TERM_TEMP = CMPLX(1.0D0,0.0D0)
    

    do mIndex = 1, 200   !-------------------loop-------------------!

        TERM_TEMP = TERM_TEMP * ( - (Y_INPUT*Y_INPUT)/(4.0d0*mIndex*mIndex) )

        Y_OUTPUT = Y_OUTPUT + TERM_TEMP

        if ( abs(TERM_TEMP) <  PROGRAM_CONSTANT%GLOBAL_TOLERANCE_FUNCTION ) exit

    end do
    
else if( MAGNITUDE> 15.0d0 .AND. MAGNITUDE<= 50.0d0 ) THEN
    
    
    call THIS%besselComplex_J0J1_miller(Y_INPUT,Y_OUTPUT, Y1_OUTPUT )
    
else  !--------------------ASYMPTOTIC VALUE-----------------------------!
   
call THIS%bessel_jn_asymp( Y_INPUT, 0, Y_OUTPUT )
     
end if



	 

end subroutine BesselJ0Complex



subroutine bessel_jn_asymp(THIS, Y_INPUT, SWITCH_OPTION, Y_OUTPUT )  
    implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
    complex*16, intent(in) :: Y_INPUT
    integer, intent(in)     :: SWITCH_OPTION
    complex*16, intent( out) :: Y_OUTPUT

 !-------------------LOCAL VARAIBLES------------------!
    complex*16 :: chi, pref
    complex*16 :: P, Q
    real(8) :: mu

    mu = 4.0d0*REAL(SWITCH_OPTION*SWITCH_OPTION)

    chi = Y_INPUT - REAL(SWITCH_OPTION)*PROGRAM_CONSTANT%PI_CONSTANT/2.0d0 - PROGRAM_CONSTANT%PI_CONSTANT/4.0d0
    pref = sqrt(2.0d0/(PROGRAM_CONSTANT%PI_CONSTANT*Y_INPUT))

    ! ------------------------------------------------------------
    ! P_nu(z) correction terms
    ! ------------------------------------------------------------
    P = cmplx(1.0d0, 0.0d0)

    P = P - ((mu-1.0d0)*(mu-9.0d0)) / &
            (2.0d0*(8.0d0*Y_INPUT)**2)

    P = P + ((mu-1.0d0)*(mu-9.0d0)*(mu-25.0d0)*(mu-49.0d0)) / &
            (24.0d0*(8.0d0*Y_INPUT)**4)

    ! ------------------------------------------------------------
    ! Q_nu(z) correction terms
    ! ------------------------------------------------------------
    Q = ((mu-1.0d0)/(8.0d0*Y_INPUT))

    Q = Q - ((mu-1.0d0)*(mu-9.0d0)*(mu-25.0d0)) / &
            (6.0d0*(8.0d0*Y_INPUT)**3)

    Q = Q + ((mu-1.0d0)*(mu-9.0d0)*(mu-25.0d0)*(mu-49.0d0)*(mu-81.0d0)) / &
            (120.0d0*(8.0d0*Y_INPUT)**5)

    Y_OUTPUT = pref * ( P*cos(chi) - Q*sin(chi) )

end subroutine bessel_jn_asymp




subroutine BesselJ1( THIS, Y_INPUT, Y_OUTPUT )
implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
real(8), INTENT(in)  ::   Y_INPUT
real(8), intent( out)   ::   Y_OUTPUT
 
! --- Local variables -------------------------------------
	REAL( 8 )					::	yy,y2,f1,theta1
	REAL( 8 )					::	P0,P1,P2,P3,P4,P5,P6
	REAL( 8 )					::	R0,R1,R2,R3,R4,R5
	REAL( 8 )					::  S1,S2,S3,S4,S5
    
	data	P0,P1,P2,P3,P4,P5,P6		&
		/	+0.500000000D0,	-0.562499992D0,	+0.210937377D0,	&
			-0.039550040D0,	+0.004447331D0,	-0.000330547D0,	&
			+0.000015525D0	/
    
	data	R0,R1,R2,R3,R4,R5			&
		/	+0.79788459D0,	+0.01662008D0,	-0.00187002D0,	&
			+0.00068519D0,	-0.00029440D0,	+0.00006952D0	/
    
	data	S1,S2,S3,S4,S5				&
		/	+0.12499895D0,	-0.00605240D0,	+0.00135825D0,	&
			-0.00049616D0,	+0.00011531D0	/

	if(Y_INPUT <= 3.0D0) then
		yy	=	Y_INPUT/3.0D0
		y2	=	yy*yy
		Y_OUTPUT	=	P0+(P1+(P2+(P3+(P4+(P5+P6*y2)*y2)*y2)*y2)*y2)*y2

		Y_OUTPUT	=	Y_OUTPUT*Y_INPUT
	else
		yy	=	3.0D0/Y_INPUT
		y2	=	yy*yy
		f1			=	R0+(R1+(R2+(R3+(R4+R5*y2)*y2)*y2)*y2)*y2

		theta1		=	 Y_INPUT	-	0.75D0*PROGRAM_CONSTANT%PI_CONSTANT		&
						+(S1+(S2+(S3+(S4+S5*y2)*y2)*y2)*y2)*yy

		Y_OUTPUT	=	f1*dcos(theta1)/dsqrt(Y_INPUT)
	end if



end subroutine BesselJ1
 

subroutine BesselJ1Complex( THIS, Y_INPUT, Y_OUTPUT )
implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
complex*16, INTENT(in)     ::   Y_INPUT
complex*16, INTENT( out)   ::   Y_OUTPUT
 
!----------------------LOCAL VALUE---------------------------!
complex*16 ::  TERM_TEMP,phase,sqrt_term,Y1_OUTPUT
integer :: mIndex 
 
real(8)  ::  MAGNITUDE
    
 MAGNITUDE    =  ABS(Y_INPUT)
if(MAGNITUDE<= 15.0d0 )then
 
    
    TERM_TEMP = Y_INPUT / 2.0d0
    Y_OUTPUT   = TERM_TEMP

    do mIndex = 1, 200

        TERM_TEMP = TERM_TEMP * ( -(Y_INPUT*Y_INPUT)/(4.0d0*mIndex*(mIndex+1)) )

        Y_OUTPUT = Y_OUTPUT + TERM_TEMP

        if ( abs(TERM_TEMP) < PROGRAM_CONSTANT%GLOBAL_TOLERANCE_FUNCTION  ) exit

    end do
else if( MAGNITUDE> 15.0d0 .AND. MAGNITUDE<= 50.0d0 ) THEN
    
    call THIS%besselComplex_J0J1_miller(Y_INPUT,Y1_OUTPUT, Y_OUTPUT )
    
    
else  !--------------------ASYMPTOTIC VALUE-----------------------------!
   
 
  call THIS%bessel_jn_asymp( Y_INPUT, 1, Y_OUTPUT )
 
    
    
    
end if



	 

end subroutine BesselJ1Complex

subroutine StruveH0( THIS, Y_INPUT, Y_OUTPUT )
implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
real(8), INTENT(in)  ::   Y_INPUT
real(8), intent( out)   ::   Y_OUTPUT
 
! --- Local variables -------------------------------------

	integer					::	ii
	REAL( 8)					::	P0,P1,P2
	REAL( 8)					::	P3,P4,P5
	REAL( 8)					::	a0,a1,a2,a3
	REAL( 8)					::	b1,b2,b3
	REAL( 8)					::	c1,c2
	REAL( 8)					::	yy 

	if(Y_INPUT <= 3.0D0) then
        
		yy	=	(Y_INPUT/3.0D0)**2
        
		P0	=	+1.909859164D0
		P1	=	-1.909855001D0
		P2	=	+0.687514637D0
		P3	=	-0.126164557D0
 		P4	=	+0.013828813D0
		P5	=	-0.000876918D0
        
		Y_OUTPUT	=	P0+(P1+(P2+(P3+(P4+P5*yy)*yy)*yy)*yy)*yy
        
		Y_OUTPUT	=	Y_OUTPUT*(Y_INPUT/3.0D0)
        
    else
        
		yy	=	(3.0D0/Y_INPUT)**2

		a0	=	0.99999906D0
		a1	=	4.77228920D0
		a2	=	3.85542044D0
		a3	=	0.32303607D0

		b1	=	4.88331068D0
		b2	=	4.28957333D0
		b3	=	0.52120508D0

		c1	=	2.0D0*(a0	+	(a1+(a2+a3*yy)*yy)*yy) 
		c2	=	PROGRAM_CONSTANT%PI_CONSTANT*Y_INPUT*(1.0D0+	(b1+(b2+b3*yy)*yy)*yy) 
							
        CALL THIS%BesselY0(Y_INPUT, Y_OUTPUT)		
        
		Y_OUTPUT	=	Y_OUTPUT + c1/c2													
																				
	end if
 
end subroutine  StruveH0


SUBROUTINE BesselY0( THIS, Y_INPUT, Y_OUTPUT )
implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
real(8), INTENT(in)  ::   Y_INPUT
real(8), intent( out)   ::   Y_OUTPUT
  
! --- Local variables -------------------------------------
	REAL(8)				::	f0,theta0
 	real(8)             ::  TEMP_VALUE		

	if(Y_INPUT <= 3.0D0) then
        call THIS%BesselJ0(Y_INPUT, TEMP_VALUE )
		Y_OUTPUT	=	(2.0D0/PROGRAM_CONSTANT%PI_CONSTANT)*dlog(Y_INPUT/2.0D0)*TEMP_VALUE	&	
						+0.367466907D0							&
						+0.605593797D0*(Y_INPUT/3.0D0)**2			&														
						-0.743505078D0*(Y_INPUT/3.0D0)**4			&														
						+0.253005481D0*(Y_INPUT/3.0D0)**6			&														
						-0.042619616D0*(Y_INPUT/3.0D0)**8			&														
						+0.004285691D0*(Y_INPUT/3.0D0)**10			&														
						-0.000250716D0*(Y_INPUT/3.0D0)**12														
	else
		f0			=	 0.79788454D0					&
						-0.00553897D0*(3.0D0/Y_INPUT)**2		&														
						+0.00099336D0*(3.0D0/Y_INPUT)**4		&														
						-0.00044346D0*(3.0D0/Y_INPUT)**6		&														
						+0.00020445D0*(3.0D0/Y_INPUT)**8		&														
						-0.00004959D0*(3.0D0/Y_INPUT)**10														

		theta0		=	 Y_INPUT		-	0.25D0*PROGRAM_CONSTANT%PI_CONSTANT			&
						-0.04166592D0*(3.0D0/Y_INPUT)**1		&														
						+0.00239399D0*(3.0D0/Y_INPUT)**3		&														
						-0.00073984D0*(3.0D0/Y_INPUT)**5		&														
						+0.00031099D0*(3.0D0/Y_INPUT)**7		&														
						-0.00007605D0*(3.0D0/Y_INPUT)**9														

		Y_OUTPUT	=	f0*dsin(theta0)/dsqrt(Y_INPUT)																		

	end if
 
end SUBROUTINE BesselY0


 SUBROUTINE BesselY1( THIS, Y_INPUT, Y_OUTPUT )
implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
real(8), INTENT(in)  ::   Y_INPUT
real(8), intent( out)   ::   Y_OUTPUT

! --- Local variables -------------------------------------
	REAL(8)				::	f1,theta1,TEMP_VALUE
 			

	if(Y_INPUT <= 3.0D0) then
         call THIS%BesselJ1(Y_INPUT, TEMP_VALUE )
		Y_OUTPUT	=	(2.0D0/PROGRAM_CONSTANT%PI_CONSTANT)*(dlog(Y_INPUT/2.0D0)*TEMP_VALUE-1.0D0/Y_INPUT)	&	
						+0.07373571D0*(Y_INPUT/3.0D0)**1				&														
						+0.72276433D0*(Y_INPUT/3.0D0)**3				&														
						-0.43885620D0*(Y_INPUT/3.0D0)**5				&														
						+0.10418264D0*(Y_INPUT/3.0D0)**7				&														
						-0.01340825D0*(Y_INPUT/3.0D0)**9				&														
						+0.00094249D0*(Y_INPUT/3.0D0)**11														
	else
		f1			=	 0.79788459D0						&
						+0.01662008D0*(3.0D0/Y_INPUT)**2		&														
						-0.00187002D0*(3.0D0/Y_INPUT)**4		&														
						+0.00068519D0*(3.0D0/Y_INPUT)**6		&														
						-0.00029440D0*(3.0D0/Y_INPUT)**8		&														
						+0.00006952D0*(3.0D0/Y_INPUT)**10														

		theta1		=	 Y_INPUT		-	3.0D0*PROGRAM_CONSTANT%PI_CONSTANT/4.0D0		&
						+0.12499895D0*(3.0D0/Y_INPUT)**1		&														
						-0.00605240D0*(3.0D0/Y_INPUT)**3		&														
						+0.00135825D0*(3.0D0/Y_INPUT)**5		&														
						-0.00049616D0*(3.0D0/Y_INPUT)**7		&														
						+0.00011531D0*(3.0D0/Y_INPUT)**9														

		Y_OUTPUT	=	f1*dsin(theta1)/dsqrt(Y_INPUT)																		

	end if
 
 end SUBROUTINE BesselY1

 
 SUBROUTINE StruveH1( THIS, Y_INPUT, Y_OUTPUT )
implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
real(8), INTENT(in)     ::   Y_INPUT
real(8), intent( out)   ::   Y_OUTPUT
 
 

! --- Local variables -------------------------------------

	integer					::	ii
	REAL*8					::	P1,P2,P3
	REAL*8					::	P4,P5,P6
	REAL*8					::	a0,a1,a2,a3
	REAL*8					::	b1,b2,b3
	REAL*8					::	c1,c2,yy
 			

	if(Y_INPUT <= 3.0D0) then
        
		yy	=	(Y_INPUT/3.0D0)**2
        
		P1	=	+1.909859286D0
		P2	=	-1.145914713D0
		P3	=	+0.294656958D0
		P4	=	-0.042070508D0
 		P5	=	+0.003785727D0
		P6	=	-0.000207183D0
      
		Y_OUTPUT	=	(P1+(P2+(P3+(P4+(P5+P6*yy)*yy)*yy)*yy)*yy)*yy

    else
        
		yy	=	(3.0D0/Y_INPUT)**2

		a0	=	1.00000004D0
		a1	=	3.92205313D0
		a2	=	2.64893033D0
		a3	=	0.27450895D0

		b1	=	3.81095112D0
		b2	=	2.26216956D0
		b3	=	0.10885141D0

		c1	=	2.0D0*(a0	+	(a1+(a2+a3*yy)*yy)*yy) 
		c2	=	PROGRAM_CONSTANT%PI_CONSTANT*(1.0D0	+	(b1+(b2+b3*yy)*yy)*yy) 

        call THIS%BesselY1(Y_INPUT, Y_OUTPUT )
		Y_OUTPUT	=	Y_OUTPUT + c1/c2	 

	end if

 
 end SUBROUTINE StruveH1
 
 
 subroutine BesselK0( THIS, Y_INPUT, Y_OUTPUT )
 
 implicit none
 
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS

real(8), INTENT( in )     ::    Y_INPUT
real(8), INTENT( out)     ::    Y_OUTPUT
 
!--------------------LOCAL VARIABLES---------------------------!

integer  ::  II 
real(8)  ::  II_REAL, II_REAL_INVERSE,II_REAL_INVSQUARE
real(8)  ::     I0X_TEMP
real(8)  ::    Y_TEMP
real(8)  ::  HK, TERM, SUMM,TEMP_VALUE
real(8)  ::   TEMP1, TEMP2, TEMP3, TEMP4, TEMP5
real(8)  ::  PREF_TEMP, AK,K0E_VALUE



!EPS_ERROR = 1.0E-12


if( Y_INPUT <= 2.0D0 )then

    
    call THIS%I0_SERIES( Y_INPUT, I0X_TEMP )
    
    Y_TEMP = 0.250D0*Y_INPUT*Y_INPUT
     ! k=0 term: (H0 - gamma)*1 = -gamma
    HK  = 0.0D0
    TERM = 1.0D0
    SUMM  = - THIS%GAMA_CONSTANT
    
    do II = 1, THIS%NUMBER_TERM   !-----------------------LOOP --------------------BEGIN-------------------------!
        					 !-----------------------LOOP --------------------BEGIN-------------------------!
        II_REAL = real( II )
        
        II_REAL_INVERSE = 1.0D0/II_REAL
 
        II_REAL_INVSQUARE = II_REAL_INVERSE*II_REAL_INVERSE
     
        TERM = TERM * Y_TEMP*II_REAL_INVSQUARE
        
        
       ! Harmonic number Hk = H_{k-1} + 1/k 
        HK = HK + 1.0D0*II_REAL_INVERSE
        TEMP_VALUE =  (HK - THIS%GAMA_CONSTANT)*TERM
        SUMM = SUMM + TEMP_VALUE
        
        if( DABS( TEMP_VALUE ) <= THIS%EPS_ERROR*DABS( SUMM )  ) EXIT
        
    end do   !-----------------------LOOP --------------------BEGIN-------------------------!
    		 !-----------------------LOOP --------------------BEGIN-------------------------!
    
    
    Y_OUTPUT = - LOG( 0.50D0*Y_INPUT )*I0X_TEMP + SUMM
    
else if( Y_INPUT > 2.0D0   .AND. Y_INPUT  <= 100.0D0 )then     !------------INTEGRAL FORM------------!
    
    
   call THIS%K0E_LARGE_INTEGRAL( Y_INPUT, K0E_VALUE )  !k1e_val 
   
    Y_OUTPUT = DEXP(-Y_INPUT) * K0E_VALUE    
    
else if( Y_INPUT > 100.0D0   .AND. Y_INPUT  <= 700.0D0 )then  !------------ASYMTOTICAL FORM------------!
    
    ! K0(x) for x > ~2 using asymptotic series:
    ! K0(x) ~ sqrt(pi/(2x))*exp(-x) * sum_{k>=0} a_k / x^k
    ! with a_0=1, a_k = a_{k-1} * ( (2k-1)^2 / (8k) )   
   call THIS%K0E_LARGE( Y_INPUT, K0E_VALUE )  !k1e_val 
   
    Y_OUTPUT = DEXP(-Y_INPUT) * K0E_VALUE
    
else  !------Y_INPUT  > 700.0D0------!

 Y_OUTPUT = 0.0D0
    
end if


 
 
 end subroutine BesselK0
 
 
 subroutine BesselK1( THIS, Y_INPUT, Y_OUTPUT )
 
 implicit none
 
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS

real(8), INTENT( in )     ::    Y_INPUT
real(8), INTENT( out)     ::    Y_OUTPUT
 
!--------------------LOCAL VARIABLES---------------------------!

integer  ::  II 
real(8)  ::  II_REAL,II_REALP1,  II_REAL_INVERSE,II_REALP1_INVERSE, II_REAL_INVSQUARE
real(8)  ::     I1X_TEMP
real(8)  ::    Y_TEMP
real(8)  ::  HK, HKP1, TERM, SUMM,TEMP_VALUE
real(8)   :: Y_INPUT_INV, K1E_VALUE
 
 

 

if( Y_INPUT <= 2.0D0 )then
    
  
    call THIS%I1_SERIES( Y_INPUT, I1X_TEMP )
    
    Y_TEMP = 0.250D0*Y_INPUT*Y_INPUT
     ! k=0 term: (H0 - gamma)*1 = -gamma
    
    HK  = 0.0D0
    HKP1  = 1.0D0
    
    
    TERM = 1.0D0
   
    SUMM   = (HK + HKP1 - 2.0D0*THIS%GAMA_CONSTANT ) * term
    
    
    
    
    do II = 1, THIS%NUMBER_TERM   !-----------------------LOOP --------------------BEGIN-------------------------!
        					 !-----------------------LOOP --------------------BEGIN-------------------------!
       
 
        II_REAL = real( II )
        II_REALP1 = real( II +1 )
        
        II_REAL_INVERSE = 1.0D0/II_REAL
        II_REALP1_INVERSE = 1.0D0/II_REALP1
        
        II_REAL_INVSQUARE = II_REAL_INVERSE*II_REALP1_INVERSE
     
        TERM = TERM * Y_TEMP*II_REAL_INVSQUARE 
        
        
       ! Harmonic number Hk = H_{k-1} + 1/k 
        HK = HK + II_REAL_INVERSE
        HKP1 = HKP1 + II_REALP1_INVERSE
        
        !TEMP5 = HK + HKP1 - 2.0D0*THIS%GAMA_CONSTANT
       ! TERM = TERM*SCALE_INVERSE
        
        TEMP_VALUE =  (HK + HKP1 - 2.0D0*THIS%GAMA_CONSTANT)*TERM
        
        
        
        SUMM = SUMM + TEMP_VALUE
        
        if( DABS( TEMP_VALUE ) <= THIS%EPS_ERROR*DABS( SUMM )  ) EXIT
        
    end do   !-----------------------LOOP --------------------BEGIN-------------------------!
    		 !-----------------------LOOP --------------------BEGIN-------------------------!
    
    Y_INPUT_INV = 1.0D0/Y_INPUT
    
!TEMP1 = DLOG( 0.50D0*Y_INPUT)*I1X_TEMP
!TEMP2 = 0.50D0*Y_INPUT*SUMM


    Y_OUTPUT =  Y_INPUT_INV  + DLOG( 0.50D0*Y_INPUT)*I1X_TEMP  - 0.250D0*Y_INPUT*SUMM
 
    
    
else   if( Y_INPUT > 2.0D0   .AND. Y_INPUT  <= 100.0D0 )then
    
    ! K0(x) for x > ~2 using asymptotic series:
    ! K0(x) ~ sqrt(pi/(2x))*exp(-x) * sum_{k>=0} a_k / x^k
    ! with a_0=1, a_k = a_{k-1} * ( (2k-1)^2 / (8k) )   
    
    call THIS%K1E_LARGE_INTEGRAL( Y_INPUT, K1E_VALUE )  !k1e_val

     Y_OUTPUT = DEXP(-Y_INPUT ) * K1E_VALUE
 
else if( Y_INPUT > 100.0D0   .AND. Y_INPUT  <= 700.0D0  )then
    
      call THIS%K1E_LARGE( Y_INPUT, K1E_VALUE )  !k1e_val

     Y_OUTPUT = DEXP(-Y_INPUT ) * K1E_VALUE  
    
else
    
    
    
 Y_OUTPUT = 0.0D0
  
    
end if


 
 
 end subroutine BesselK1
 
 
 subroutine K0E_LARGE( THIS, Y_INPUT, Y_OUTPUT )
 
 implicit none
 
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS

real(8), INTENT( in )     ::    Y_INPUT
real(8), INTENT( out)     ::    Y_OUTPUT
 
!--------------------LOCAL VARIABLES---------------------------!

integer  ::  II 
real(8)  ::  II_REAL,II_REALP1,  II_REAL_INVERSE,II_REALP1_INVERSE, II_REAL_INVSQUARE
real(8)  ::     I1X_TEMP
real(8)  ::    Y_TEMP
real(8)  ::  HK, HKP1, TERM, SUMM,TEMP_VALUE
real(8)  ::   TEMP1, TEMP2, TEMP3, TEMP4, TEMP5
real(8)  ::  PREF_TEMP, AK, Y_INPUT_INV,LAST_ABS


    ! Scaled K0e(x) = exp(x)*K0(x) for x > 2 using asymptotic series:
    ! K0e ~ sqrt(pi/(2x)) * sum_{k>=0} a_k / x^k
    ! a_0=1, a_k = a_{k-1} * ((2k-1)^2/(8k))
    
    TEMP1 =   2.0D0*Y_INPUT
    
    PREF_TEMP = DSQRT( PROGRAM_CONSTANT%PI_CONSTANT/ TEMP1 )     ! * DEXP( -Y_INPUT ) 
   
      SUMM = 1.00D0
      AK   = 1.0D0
      LAST_ABS = HUGE( 1.0D0 )
      
       do II = 1, THIS%NUMBER_TERM  !-----------------------LOOP --------------------BEGIN-------------------------!
           					   !-----------------------LOOP --------------------BEGIN-------------------------!
           II_REAL = real( II )      
           TEMP2 = 2.0D0*II_REAL - 1.0D0
           TEMP3 = TEMP2**2
           
           TEMP4 = 8.0D0*II_REAL
           
           
          AK = AK * TEMP3/ TEMP4  
           
          TEMP5 = Y_INPUT**II
          
          TERM = AK/TEMP5
           
          SUMM = SUMM + TERM
          ! optimal truncation: stop when term starts increasing
          IF(DABS( TERM ) > LAST_ABS ) EXIT
          LAST_ABS = DABS( TERM)
        
       if( DABS( TERM ) <= THIS%EPS_ERROR*DABS( SUMM )  ) EXIT
          
           
       end DO   !-----------------------LOOP --------------------BEGIN-------------------------!
       			!-----------------------LOOP --------------------BEGIN-------------------------!
       
     Y_OUTPUT = PREF_TEMP*SUMM
    
  
 
  end subroutine K0E_LARGE
 
  subroutine K0E_LARGE_INTEGRAL( THIS, Y_INPUT, Y_OUTPUT )
 
 implicit none
 
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS

real(8), INTENT( in )     ::    Y_INPUT
real(8), INTENT( out)     ::    Y_OUTPUT
 
!--------------------LOCAL VARIABLES---------------------------!

integer  ::  II 
real(8)  ::  II_REAL 
 
real(8)  ::    TERM, SUMM 
real(8)  ::   TEMP1, TEMP2, TEMP3, TEMP4 
 


    if (Y_INPUT <= 0.0d0) then
        
      Y_OUTPUT = huge(1.0d0)
      return
      
    end if
    
        SUMM = 0.0d0
    TERM = 0.0d0
    
     do II   = 0, THIS%NUMBER_TERM
         
       II_REAL = REAL( II  )
      TEMP1 = THIS%STEP_SIZE *II_REAL
      
      TEMP2  = DSINH( TEMP1 )

      ! integrand: exp(-x*(cosh(t)-1)) * cosh(u)
      ! guard: cosh(t) can overflow for huge t, but the exponential then underflows to 0 anyway.
      TEMP3  = DCOSH( TEMP2 )    - 1.0d0
      if (TEMP3 > 750.0d0/Y_INPUT ) then
          
        TEMP4  = 0.0d0
        
      else
          
       TEMP4 = DEXP(-Y_INPUT*TEMP3) * DCOSH( TEMP1 )
       
      end if

      if (II   == 0) then
          
        SUMM = SUMM + 0.5d0*TEMP4
        
      else
          
        SUMM = SUMM + TEMP4
        
      end if

      ! stopping rule: once terms are negligible for many steps
      if (  TEMP4 < THIS%EPS_ERROR*MAX(1.0d0, SUMM*THIS%STEP_SIZE )  ) then
          
        TERM = TERM + 1.0d0
        
        if (TERM >= 200.0d0) exit   ! require sustained smallness
     else
        TERM = 0.0d0
     end if
     
     
    end do

    Y_OUTPUT = SUMM * THIS%STEP_SIZE   
    
   
  
 
  end subroutine K0E_LARGE_INTEGRAL
  
  
  
  subroutine K1E_LARGE( THIS, Y_INPUT, Y_OUTPUT )
 
 implicit none
 
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS

real(8), INTENT( in )     ::    Y_INPUT
real(8), INTENT( out)     ::    Y_OUTPUT
 
!--------------------LOCAL VARIABLES---------------------------!

integer  ::  II 
real(8)  ::  II_REAL,II_REALP1,  II_REAL_INVERSE,II_REALP1_INVERSE, II_REAL_INVSQUARE
real(8)  ::     I1X_TEMP
real(8)  ::     Y_TEMP
real(8)  ::  HK, HKP1, TERM, SUMM,TEMP_VALUE
real(8)  ::   TEMP1, TEMP2, TEMP3, TEMP4, TEMP5
real(8)  ::  PREF_TEMP, AK, Y_INPUT_INV,LAST_ABS



 
    
    ! K0(x) for x > ~2 using asymptotic series:
    ! K0(x) ~ sqrt(pi/(2x))*exp(-x) * sum_{k>=0} a_k / x^k
    ! with a_0=1, a_k = a_{k-1} * ( (2k-1)^2 / (8k) )   
    
    TEMP1 =  2.0D0*Y_INPUT
    
       PREF_TEMP = DSQRT( PROGRAM_CONSTANT%PI_CONSTANT/ TEMP1 )    !NO DEXP( -Y_INPUT ) 
       
       
      SUMM= 1.00D0
      AK = 1.0D0
      
      LAST_ABS = HUGE( 1.0D0 )
       do II = 1, THIS%NUMBER_TERM  !-----------------------LOOP --------------------BEGIN-------------------------!
           					   !-----------------------LOOP --------------------BEGIN-------------------------!
           II_REAL = real( II )
    
           TEMP2 = 2.0*II_REAL - 1.0D0
           
           TEMP3 = 4.0D0*II_REAL - TEMP2*TEMP2
           TEMP4 = 8.0D0*II_REAL
    
           
          AK = AK *TEMP3/ TEMP4   
           
          TEMP5 = Y_INPUT**II
          
          TERM = AK/TEMP5
           
          SUMM = SUMM + TERM
              ! optimal truncation
      if (DABS(TERM) > LAST_ABS) exit
      LAST_ABS = DABS(TERM)
      
      
           if( DABS( TERM ) <= THIS%EPS_ERROR*DABS( SUMM )  ) EXIT
           
           
       end DO   !-----------------------LOOP --------------------BEGIN-------------------------!
       			!-----------------------LOOP --------------------BEGIN-------------------------!
       
     Y_OUTPUT = PREF_TEMP*SUMM
    
 
 
 
  end subroutine K1E_LARGE
  
 subroutine K1E_LARGE_INTEGRAL( THIS, Y_INPUT, Y_OUTPUT )
 
 implicit none
 
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS

real(8), INTENT( in )     ::    Y_INPUT
real(8), INTENT( out)     ::    Y_OUTPUT
 
!--------------------LOCAL VARIABLES---------------------------!

integer  ::  II 
real(8)  ::  II_REAL 
 
real(8)  ::    TERM, SUMM 
real(8)  ::   TEMP1, TEMP2, TEMP3, TEMP4 
 


    if (Y_INPUT <= 0.0d0) then
        
      Y_OUTPUT = huge(1.0d0)
      return
      
    end if
    
        SUMM = 0.0d0
    TERM = 0.0d0
    
     do II   = 0, THIS%NUMBER_TERM
         
       II_REAL = REAL( II  )
      TEMP1 = THIS%STEP_SIZE *II_REAL
      
      TEMP2  = DSINH( TEMP1 )

      ! integrand: exp(-x*(cosh(t)-1)) * cosh(u)
      ! guard: cosh(t) can overflow for huge t, but the exponential then underflows to 0 anyway.
      
      
      if (TEMP2 > 20.0D0 ) then
          
        TEMP4  = 0.0d0
        
      else
       TEMP3  = DCOSH( TEMP2 )    - 1.0d0   
       TEMP4 = DEXP(-Y_INPUT*TEMP3) * DCOSH( TEMP1 )*DCOSH( TEMP2 )
       
      end if

      if (II   == 0) then
          
        SUMM = SUMM + 0.5d0*TEMP4
        
      else
          
        SUMM = SUMM + TEMP4
        
      end if

      ! stopping rule: once terms are negligible for many steps
      if (  TEMP4 < THIS%EPS_ERROR*MAX(1.0d0, SUMM*THIS%STEP_SIZE )  ) then
          
        TERM = TERM + 1.0d0
        
        if (TERM >= 200.0d0) exit   ! require sustained smallness
     else
        TERM = 0.0d0
     end if
     
     
    end do

    Y_OUTPUT = SUMM * THIS%STEP_SIZE   
 
 
  end subroutine K1E_LARGE_INTEGRAL  
 
 subroutine I0_SERIES(  THIS, Y_INPUT, Y_OUTPUT )
 implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
real(8), INTENT(in)     ::   Y_INPUT
real(8), intent( out)   ::   Y_OUTPUT

!------------------LOCAL VARIABLES----------------!
integer  ::      II
real(8)   ::    Y_TEMP, TERM, SUMM, II_REAL

!NUMBER_TERM = 100000
!EPS_ERROR = 1.0E-12

 Y_TEMP = 0.250D0*Y_INPUT*Y_INPUT
 
 
    TERM = 1.0D0   
    SUMM = 1.0D0
                             !-----------------------LOOP --------------------BEGIN-------------------------!
    do II = 1,  THIS%NUMBER_TERM  !-----------------------LOOP --------------------BEGIN-------------------------!

        II_REAL = real( II )
        
       TERM = TERM *Y_TEMP / ( II_REAL*II_REAL)
       
       SUMM = SUMM + TERM
       
       if( DABS( TERM ) <= THIS%EPS_ERROR*DABS( SUMM )  ) EXIT
       
    end do             !-----------------------LOOP --------------------BEGIN-------------------------!
                       !-----------------------LOOP --------------------BEGIN-------------------------!
    
    
Y_OUTPUT = SUMM

end subroutine I0_SERIES
 
 subroutine I1_SERIES(  THIS, Y_INPUT, Y_OUTPUT )
 implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
real(8), INTENT(in)     ::   Y_INPUT
real(8), intent( out)   ::   Y_OUTPUT

!------------------LOCAL VARIABLES----------------!
integer  ::      II
real(8)   ::    Y_TEMP, TERM, SUMM, II_REAL,II_REAL_PLUS1

!NUMBER_TERM = 100000


 Y_TEMP = 0.250D0*Y_INPUT*Y_INPUT
 
 
    TERM = 0.50D0*Y_INPUT
    
    SUMM = TERM
                             !-----------------------LOOP --------------------BEGIN-------------------------!
    do II = 1,  THIS%NUMBER_TERM  !-----------------------LOOP --------------------BEGIN-------------------------!
! term_k = term_{k-1} * y / (k*(k+1))
        II_REAL = real( II )
        II_REAL_PLUS1 = real( II +1 )
       TERM = TERM *Y_TEMP / ( II_REAL*II_REAL_PLUS1)
       
       SUMM = SUMM + TERM
       
       if( DABS( TERM ) <= THIS%EPS_ERROR*DABS( SUMM )  ) EXIT
       
    end do             !-----------------------LOOP --------------------BEGIN-------------------------!
                       !-----------------------LOOP --------------------BEGIN-------------------------!
    
    
Y_OUTPUT = SUMM

 end subroutine I1_SERIES 
 
   SUBROUTINE DISPERSION_SOLUTION(THIS, NRT,ANGULAR_FREQUENCY,WATER_DEPTH,WAVE_NUMBER )
     IMPLICIT NONE

   class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS  
   
   
     INTEGER,INTENT(IN)    :: NRT
     REAL(8),INTENT(IN)    :: ANGULAR_FREQUENCY 
     REAL(8),INTENT(IN)    ::  WATER_DEPTH
     REAL(8),DIMENSION(NRT),INTENT(OUT):: WAVE_NUMBER 
   
     
     !-------------LOCAL VARILBES----------------------------!
     integer   :: SUMM_COUNT, II
     real(8)   ::  NON_DIMENSION_RIGHT,DELTA_KBAR,K_BAR,K_BAR_NEXT,WATER_DEPTH_INVERSE
     real(8)   ::  TANH_TEMP,TANH_SQUARE_TEMP,F_FUNCTION_DERIVATE,F_FUNCTION,TEMP_VALUE
     real(8)   ::  F_FUNCTION_A, F_FUNCTION_B, A_COEFF_BAR,B_COEFF_BAR,II_REAL
     
      NON_DIMENSION_RIGHT = ANGULAR_FREQUENCY*ANGULAR_FREQUENCY /PROGRAM_CONSTANT%GRAVITY_CONSTANT

    IF (NON_DIMENSION_RIGHT.GT.0.D0.AND.NON_DIMENSION_RIGHT.LE.2.D0) THEN
        
      K_BAR=DSQRT(NON_DIMENSION_RIGHT)*(0.9994D0+0.1701D0*NON_DIMENSION_RIGHT+0.0305*NON_DIMENSION_RIGHT*NON_DIMENSION_RIGHT)
      
    ELSE
        
      TEMP_VALUE=NON_DIMENSION_RIGHT*DEXP(-2.D0*NON_DIMENSION_RIGHT)
      K_BAR=NON_DIMENSION_RIGHT+2.D0*TEMP_VALUE-6.D0*TEMP_VALUE*TEMP_VALUE
      
     ENDIF
 
  
      DELTA_KBAR = 1.0D0
      SUMM_COUNT = 0
      DO WHILE (DABS( DELTA_KBAR ) .GT. THIS%EPS_ERROR_NEWTON )  !----------------------ITERATION LOOP---------------!
        
         TANH_TEMP = DTANH( K_BAR*WATER_DEPTH)
         TANH_SQUARE_TEMP = TANH_TEMP*TANH_TEMP
         
         F_FUNCTION_DERIVATE = + TANH_TEMP + K_BAR*WATER_DEPTH*( 1.0D0 - TANH_SQUARE_TEMP )
         
         F_FUNCTION = K_BAR*TANH_TEMP - NON_DIMENSION_RIGHT
         
         DELTA_KBAR =   F_FUNCTION/F_FUNCTION_DERIVATE
         
         K_BAR = K_BAR - DELTA_KBAR
         
         SUMM_COUNT = SUMM_COUNT + 1
         
         if( SUMM_COUNT >= THIS%NEWTON_ITERATION_NUMBER ) exit
         
     end do   !----------------------ITERATION LOOP---------------!
     
     
     WAVE_NUMBER(1) =  K_BAR 
     
     
     
     
     
     WATER_DEPTH_INVERSE = 1.0D0/WATER_DEPTH
     
     
      NON_DIMENSION_RIGHT = ANGULAR_FREQUENCY*ANGULAR_FREQUENCY/PROGRAM_CONSTANT%GRAVITY_CONSTANT
 
     do SUMM_COUNT = 1, NRT - 1  
         
         II_REAL = real( SUMM_COUNT  )
 
       A_COEFF_BAR =   ( (II_REAL - 0.50d0)*PROGRAM_CONSTANT%PI_CONSTANT  + THIS%EPS_ERROR_NEWTON )*WATER_DEPTH_INVERSE  
       B_COEFF_BAR =  ( (II_REAL  )*PROGRAM_CONSTANT%PI_CONSTANT  - THIS%EPS_ERROR_NEWTON )*WATER_DEPTH_INVERSE
      !-------------INITIAL GUESS----------------!
        F_FUNCTION_A = A_COEFF_BAR*DTAN(A_COEFF_BAR*WATER_DEPTH) + NON_DIMENSION_RIGHT
        F_FUNCTION_B = B_COEFF_BAR*DTAN(B_COEFF_BAR*WATER_DEPTH) + NON_DIMENSION_RIGHT
  
            ! (fa should be ~ -alpha < 0, fb -> +inf)
        K_BAR = 0.5d0*(A_COEFF_BAR+B_COEFF_BAR)  
        F_FUNCTION = K_BAR*DTAN(K_BAR*WATER_DEPTH) + NON_DIMENSION_RIGHT
       
        
        
       
       do II =  1,  THIS%NEWTON_ITERATION_NUMBER
           
        if ( DABS( B_COEFF_BAR-A_COEFF_BAR ) <= THIS%EPS_ERROR_NEWTON*MAX(1d0, DABS(K_BAR))   ) exit 
         
         TANH_TEMP   = DTAN(K_BAR*WATER_DEPTH)
         TANH_SQUARE_TEMP = TANH_TEMP*TANH_TEMP
    
        F_FUNCTION_DERIVATE =   TANH_TEMP   +   K_BAR*WATER_DEPTH*( 1.0D0 + TANH_SQUARE_TEMP )  
         DELTA_KBAR =   F_FUNCTION/F_FUNCTION_DERIVATE    
         K_BAR_NEXT = K_BAR - DELTA_KBAR
        
       if (K_BAR_NEXT <= A_COEFF_BAR .or. K_BAR_NEXT >= B_COEFF_BAR ) then   !-------------OUTSIDE THE BRACKET--------------!
         ! bisection step
           K_BAR_NEXT = 0.50D0*(A_COEFF_BAR + B_COEFF_BAR )
           
           
       end if
       
           F_FUNCTION = K_BAR_NEXT*DTAN(K_BAR_NEXT*WATER_DEPTH) + NON_DIMENSION_RIGHT
        
    ! Update bracket using sign change with fa/fb

           
         if (F_FUNCTION*F_FUNCTION_A <= 0.0D0) then
          B_COEFF_BAR = K_BAR_NEXT
          F_FUNCTION_B = F_FUNCTION
        else
          A_COEFF_BAR = K_BAR_NEXT
          F_FUNCTION_A = F_FUNCTION
          
        end if    
      
     K_BAR = K_BAR_NEXT
      
     if (DABS( F_FUNCTION ) <= 10.0D0*THIS%EPS_ERROR_NEWTON*MAX(1.0D0, DABS(NON_DIMENSION_RIGHT))   ) exit
     
     
       
       end do  !--------------------END OF NEWTON ITERATION
       
       
   WAVE_NUMBER( SUMM_COUNT + 1 ) = K_BAR_NEXT 
      
     end do
     
     
      
     
    
   END SUBROUTINE DISPERSION_SOLUTION
   
    SUBROUTINE DISPERSION_SOLUTION_MODIFY(THIS,   WATER_DEPTH_HAT,  WAVE_NUMBER_KOBAR )
     IMPLICIT NONE

   class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS  
 
     REAL(8),  INTENT(IN)    ::  WATER_DEPTH_HAT
     REAL(8),  INTENT(OUT)   ::  WAVE_NUMBER_KOBAR 
   
     
     !-------------LOCAL VARILBES----------------------------!
     integer   :: SUMM_COUNT, II
     real(8)   ::  NON_DIMENSION_RIGHT,DELTA_KBAR,K_BAR,K_BAR_NEXT,WATER_DEPTH_INVERSE
     real(8)   ::  TANH_TEMP,TANH_SQUARE_TEMP,F_FUNCTION_DERIVATE,F_FUNCTION,TEMP_VALUE
     real(8)   ::  F_FUNCTION_A, F_FUNCTION_B, A_COEFF_BAR,B_COEFF_BAR,II_REAL
     
      NON_DIMENSION_RIGHT = WATER_DEPTH_HAT

     IF (NON_DIMENSION_RIGHT.GT.0.D0.AND.NON_DIMENSION_RIGHT.LE.2.D0) THEN
        
      K_BAR=DSQRT(NON_DIMENSION_RIGHT)*(0.9994D0+0.1701D0*NON_DIMENSION_RIGHT+0.0305*NON_DIMENSION_RIGHT*NON_DIMENSION_RIGHT)
      
    ELSE
        
      TEMP_VALUE=NON_DIMENSION_RIGHT*DEXP(-2.D0*NON_DIMENSION_RIGHT)
      K_BAR=NON_DIMENSION_RIGHT+2.D0*TEMP_VALUE-6.D0*TEMP_VALUE*TEMP_VALUE
      
     ENDIF
 !K_BAR = WATER_DEPTH_HAT
  K_BAR = K_BAR + 0.010d0
      DELTA_KBAR = 1.0D0
      SUMM_COUNT = 0
      DO WHILE (DABS( DELTA_KBAR ) .GT. THIS%EPS_ERROR_NEWTON )  !----------------------ITERATION LOOP---------------!
        
         TANH_TEMP = DTANH( K_BAR )
         TANH_SQUARE_TEMP = TANH_TEMP*TANH_TEMP
         
         F_FUNCTION_DERIVATE =  TANH_TEMP + K_BAR *( 1.0D0 - TANH_SQUARE_TEMP )
         
         F_FUNCTION = K_BAR*TANH_TEMP - NON_DIMENSION_RIGHT
         
         DELTA_KBAR =   F_FUNCTION/F_FUNCTION_DERIVATE
         
         K_BAR = K_BAR - DELTA_KBAR
         
         SUMM_COUNT = SUMM_COUNT + 1
         
         if( SUMM_COUNT >= THIS%NEWTON_ITERATION_NUMBER ) exit
         
     end do   !----------------------ITERATION LOOP---------------!
     
     
     WAVE_NUMBER_KOBAR  =  K_BAR 
     
     
 
    
    END SUBROUTINE DISPERSION_SOLUTION_MODIFY
    
    
    SUBROUTINE DISPERSION_SOLUTION_MODIFYNEW(THIS,   K_CAPTICAL_BAR,  WAVE_NUMBER_KOBAR )
     IMPLICIT NONE

   class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS  
 
     REAL(8),  INTENT(IN)    ::  K_CAPTICAL_BAR
     REAL(8),  INTENT(OUT)   ::  WAVE_NUMBER_KOBAR 
   
     
     !-------------LOCAL VARILBES----------------------------!
     integer   :: SUMM_COUNT, II
     real(8)   :: DELTA_KBAR,K_BAR,K_BAR_NEXT 
     real(8)   ::  TANH_TEMP,F_FUNCTION_DERIVATE,F_FUNCTION,TEMP_VALUE
     real(8)   ::  F_FUNCTION_A, F_FUNCTION_B, A_COEFF_BAR,B_COEFF_BAR,II_REAL, TEMP1, TEMP2
     
      K_BAR = K_CAPTICAL_BAR
 
      DELTA_KBAR = 1.0D0
      SUMM_COUNT = 0
      DO WHILE (DABS( DELTA_KBAR ) .GT. THIS%EPS_ERROR_NEWTON )  !----------------------ITERATION LOOP---------------!
        
         TANH_TEMP = DEXP( -2.0D0*K_BAR )
         
         TEMP1 =  K_BAR - K_CAPTICAL_BAR
         TEMP2 =  K_BAR + K_CAPTICAL_BAR
     
         F_FUNCTION_DERIVATE =  1.0D0 - ( 1.0D0 - 2.0D0*TEMP2 )*TANH_TEMP   !----------------------
         
         F_FUNCTION = TEMP1 - TEMP2*TANH_TEMP
         
         DELTA_KBAR =   F_FUNCTION/F_FUNCTION_DERIVATE
         
         K_BAR = K_BAR - DELTA_KBAR
         
         SUMM_COUNT = SUMM_COUNT + 1
         
         if( SUMM_COUNT >= THIS%NEWTON_ITERATION_NUMBER ) exit
         
     end do   !----------------------ITERATION LOOP---------------!
     
     
     WAVE_NUMBER_KOBAR  =  K_BAR 
     
     
 
    
   END SUBROUTINE DISPERSION_SOLUTION_MODIFYNEW
   

 
   subroutine EXPONENT_INTEGRAL_E0( THIS, X_INPUT, X_OUTPUT )
   implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
real(8), INTENT(in)     ::   X_INPUT
real(8), intent( out)   ::   X_OUTPUT

!-------------------LOCAL VARAIBLES-----------------------------!
integer   ::  KK
real(8)  :: X_INPUT_INVERSE, SUMM, TERM,ADD
real(8)  ::  KK_REAL, KK_REALP1, KK_REAL_INVERSE,KK_REALP1_INVERSE

    if (X_INPUT <= 0d0) then
       write(*,*)  'Ei(x) implemented for x > 0 only'
      PAUSE
    end if

 X_INPUT_INVERSE = 1.0D0/X_INPUT

    !------------------------------------------------
    ! Region 1: small/moderate x → series expansion
    !------------------------------------------------
    if (X_INPUT <= 40d0) then

       SUMM  = 0d0
       TERM = X_INPUT          ! term represents x^k / k!

       do KK = 1, THIS%NEWTON_ITERATION_NUMBER
           KK_REAL = real(KK)
           KK_REALP1 = KK_REAL + 1.0D0
           
           KK_REAL_INVERSE = 1.0D0/KK_REAL
           KK_REALP1_INVERSE = 1.0D0/KK_REALP1
           
          ADD = TERM*KK_REAL_INVERSE   ! x^k / (k*k!)
          SUMM = SUMM + ADD

        if (DABS( ADD ) < THIS%EPS_ERROR*DABS( SUMM + 1.0d0)) exit

          TERM = TERM * X_INPUT *KK_REALP1_INVERSE
       end do

       X_OUTPUT = THIS%GAMA_CONSTANT + DLOG( X_INPUT ) + SUMM

    else
 !-----------------------------------------------------------
  ! Compute expEi_scaled(x) = exp(-x) * Ei(x) for x > 0
  ! using the large-x asymptotic expansion
  !
  ! exp(-x)Ei(x) ≈ (1/x) * sum_{m=0}^{M-1} m!/x^m
  !
  ! This is the safest way to handle very large x (avoids overflow).
  !-----------------------------------------------------------
       SUMM  = 1.0D0
       TERM = 1.0D0

       do KK = 1, THIS%NEWTON_ITERATION_NUMBER
           KK_REAL =  real(KK)
          TERM = TERM*KK_REAL*X_INPUT_INVERSE
          SUMM  = SUMM + TERM

          if (  DABS( TERM ) < THIS%EPS_ERROR*DABS( SUMM )  ) exit
          
       end do

       X_OUTPUT = DEXP(X_INPUT)*X_INPUT_INVERSE*SUMM

    end if

 
   
   end subroutine EXPONENT_INTEGRAL_E0
   
   
 subroutine EXPONENT_INTEGRAL_E0_MODIFY( THIS, X_INPUT, X_OUTPUT )
 implicit none
class( SPECIAL_FUNCITON_TYPE ), intent(in) :: THIS
real(8), INTENT(in)     ::   X_INPUT
real(8), intent( out)   ::   X_OUTPUT

!-------------------LOCAL VARAIBLES-----------------------------!
integer   ::  KK
real(8)  :: X_INPUT_INVERSE, SUMM, TERM,ADD
real(8)  ::  KK_REAL, KK_REALP1, KK_REAL_INVERSE,KK_REALP1_INVERSE

    if (X_INPUT <= 0d0) then
       write(*,*)  'Ei(x) implemented for x > 0 only'
      PAUSE
    end if

 X_INPUT_INVERSE = 1.0D0/X_INPUT

    !------------------------------------------------
    ! Region 1: small/moderate x → series expansion
    !------------------------------------------------
    if (X_INPUT <= 40d0) then

       SUMM  = 0d0
       TERM = X_INPUT          ! term represents x^k / k!

       do KK = 1, THIS%NEWTON_ITERATION_NUMBER
           KK_REAL = real(KK)
           KK_REALP1 = KK_REAL + 1.0D0
           
           KK_REAL_INVERSE = 1.0D0/KK_REAL
           KK_REALP1_INVERSE = 1.0D0/KK_REALP1
           
          ADD = TERM*KK_REAL_INVERSE   ! x^k / (k*k!)
          SUMM = SUMM + ADD

        if (DABS( ADD ) < THIS%EPS_ERROR*DABS( SUMM + 1.0d0)) exit

          TERM = TERM * X_INPUT *KK_REALP1_INVERSE
       end do

       X_OUTPUT = THIS%GAMA_CONSTANT + DLOG( X_INPUT ) + SUMM

       X_OUTPUT = DEXP( - X_INPUT )*X_OUTPUT
    else
 !-----------------------------------------------------------
  ! Compute expEi_scaled(x) = exp(-x) * Ei(x) for x > 0
  ! using the large-x asymptotic expansion
  !
  ! exp(-x)Ei(x) ≈ (1/x) * sum_{m=0}^{M-1} m!/x^m
  !
  ! This is the safest way to handle very large x (avoids overflow).
  !-----------------------------------------------------------
  X_INPUT_INVERSE = 1.0d0/X_INPUT
  TERM = 1.0d0
  SUMM  = 1.0d0

  do KK = 0, 200
      
     TERM = TERM * real(KK+1 ) * X_INPUT_INVERSE      ! (m+1)! / x^(m+1) relative update
     SUMM  = SUMM + TERM
     if (abs(TERM) <= THIS%EPS_ERROR*abs(SUMM)) exit
     if (real(KK +2 ) > X_INPUT) exit            ! stop before divergence
  end do

  X_OUTPUT = X_INPUT_INVERSE * SUMM
 
    end if
    
   end subroutine EXPONENT_INTEGRAL_E0_MODIFY
   
end module special_function_module