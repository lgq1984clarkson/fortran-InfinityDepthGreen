module INFINITE_DEPTH_GREEN_MODULE_GAUSS
    
    use BASIC_GREENFUNCTION_MODULE
    use polynominal_module
    use special_function_module
    USE MODEL_CONSTANT_PARAMTERS
    use GAUSS_LAGUREE_MODULE
    use GAUSS_LEDENDRE_MODULE
    
  implicit none
  
 
    
    type, EXTENDS(  BASIC_GREEN_FREESURFACE  )   :: INFINITE_GREEN_GAUSS
        
     INTEGER      ::   GAUSS_TYPE_FLAG = 1     !------------------DEFAULT GAUSS LAGUERRE METHOD
     integer      ::   NUMBER_GAUSS_SEEDS = 125
     real(8)      ::   WAVE_NUMBER
       
     CLASS(SPECIAL_FUNCITON_TYPE), allocatable   ::   SPECIAL_FUNCTION
     class(GAUSS_LEGENDRE_TYPE),   allocatable   ::   GAUSS_LEGENDRE
     class(GAUSS_LAGUERRE_TYPE),   allocatable   ::   GAUSS_LAGUERRE
        
    contains
    
     procedure  ::   ALLOCATE_REQUIRED_FUNCTION
     procedure  ::   UPDATE_FILED_SOURCE_INFORMATION  =>  UPDATE_INFORMAITON_INFINITEGAUSS
   ! procedure  ::   CALCULATE_GF  =>  CALCULATE_GF_INFINITE   !-------------FEILD AND FIELD---------!
   ! procedure  ::   CALCULATE_GF_FIELDSOURCE  =>  CALCULATE_GF_INFINITE_FIELDSOURCE  !-------FIELD AND SOURCE----------!
   ! procedure  ::   CALCULATE_GF_SOURCE  =>  CALCULATE_GF_INFINITE_SOURCESOURCE !-------SOURCE AND SOURCE----------!
   ! 
   ! procedure  ::   CALCULATE_GF_HORIZONTAL  =>   CALCULATE_GF_HORIZONTALINFINITENONDIMENSION
     procedure  ::   CALCULATE_GF_HORIZONTAL_SEPERATE => CALCULATE_HV_GAUSSNONDIMENSION 
   ! procedure  ::  PLOT_DIAGRAM
   ! procedure  ::  PLOT_DIAGRAM2
   ! procedure  ::  CALCULATE_GF_INFINITE_NONDIMENSION
   ! procedure  ::  UPDATE_INFORMAITON_INFINITE_TYPE2
     
    procedure     ::     CALCUALTE_GAUSSLAGUERRE_HVFIXORDER
    procedure     ::     CALCUALTE_GAUSSLEGENDRE_HVADAPTIVE
    procedure     ::     CALCUALTE_GAUSSLEGENDRE_HVFIXORDER
    
   procedure      ::     CALCULATE_HV_GAUSSNONDIMENSION_IAMGE
    
    end type INFINITE_GREEN_GAUSS
    
    
    
    contains
    
    
    subroutine CALCULATE_HV_GAUSSNONDIMENSION(   THIS,XBAR, YBAR,DBAR,  GREEN_1ST_HRV , GREEN_2ND_HRV  )       
    implicit NONE
    class( INFINITE_GREEN_GAUSS), intent( inout) ::  THIS
    real(8),  intent( in )  :: XBAR, YBAR,DBAR
    complex*16,  dimension(:),  intent( OUT )  ::   GREEN_1ST_HRV
    complex*16,  dimension(:),  intent( OUT ), OPTIONAL  ::   GREEN_2ND_HRV
    !-------------------------LOCAL VARAIBLES------------------------------------!
    integer  ::  JJ
    
    REAL(8), dimension(3) :: GREEN_1STHR_VREAL,GREEN_1STHV_IMAGE,  GREEN_2NDHRV_REAL,GREEN_2NDHV_IMAGE
    
 
    if  (PRESENT(GREEN_2ND_HRV)  )then
        
    select case( THIS%GAUSS_TYPE_FLAG)         
    case(1)
        
        call  THIS%CALCUALTE_GAUSSLAGUERRE_HVFIXORDER(   XBAR, YBAR, GREEN_1STHR_VREAL, GREEN_2NDHRV_REAL )
        
    case(2)
        
        call THIS%CALCUALTE_GAUSSLEGENDRE_HVFIXORDER(   XBAR, YBAR,GREEN_1STHR_VREAL, GREEN_2NDHRV_REAL )
    case(3)
        
        call THIS%CALCUALTE_GAUSSLEGENDRE_HVADAPTIVE(   XBAR, YBAR, GREEN_1STHR_VREAL, GREEN_2NDHRV_REAL )
   end select 
    
    
        call THIS%CALCULATE_HV_GAUSSNONDIMENSION_IAMGE( XBAR, YBAR, GREEN_1STHV_IMAGE, GREEN_2NDHV_IMAGE )
    
    
    do JJ = 1, 3
        
    GREEN_1ST_HRV( JJ ) = CMPLX( GREEN_1STHR_VREAL( JJ ), GREEN_1STHV_IMAGE( JJ ) )
    GREEN_2ND_HRV( JJ ) =  CMPLX( GREEN_2NDHRV_REAL( JJ ), GREEN_2NDHV_IMAGE( JJ ) )
    
    end do
        
        
    else  !------------------------NO ADDTIONAL 2ND RESULTS------------------------!
        
        select case( THIS%GAUSS_TYPE_FLAG)       
            
    case(1)
        
        call  THIS%CALCUALTE_GAUSSLAGUERRE_HVFIXORDER(   XBAR, YBAR, GREEN_1STHR_VREAL  )
        
    case(2)
        
        call THIS%CALCUALTE_GAUSSLEGENDRE_HVFIXORDER(   XBAR, YBAR,GREEN_1STHR_VREAL  )
    case(3)
        
        call THIS%CALCUALTE_GAUSSLEGENDRE_HVADAPTIVE(   XBAR, YBAR, GREEN_1STHR_VREAL  )
   end select 
    
    
    call   THIS%CALCULATE_HV_GAUSSNONDIMENSION_IAMGE( XBAR, YBAR, GREEN_1STHV_IMAGE  )   !-----------------------  NON-DIEMNSION------------------------!
    
    
    do JJ = 1, 3
        
       GREEN_1ST_HRV( JJ ) = CMPLX( GREEN_1STHR_VREAL( JJ ), GREEN_1STHV_IMAGE( JJ ) )
       
    end do    
        
        
    end if
    
    
    
    
    end subroutine CALCULATE_HV_GAUSSNONDIMENSION
    
    
    subroutine CALCULATE_HV_GAUSSNONDIMENSION_IAMGE( THIS, XBAR, Y_BAR, GREEN_1STHV, GREEN_2NDHV )
    implicit none
       class( INFINITE_GREEN_GAUSS), intent( inout) ::  THIS
    real(8),  intent( in )  :: XBAR, Y_BAR
    real(8), dimension(:), intent(OUT)  ::   GREEN_1STHV
    real(8),dimension(:),  intent(OUT),optional   ::   GREEN_2NDHV
    
    !--------------------------------LOCAL VARIABLES----------------------------------------!
    REAL(8) :: K0_BAR, K0BAR_SQUARE, KOBAR_Y,COMM_TERM,K0_XBAR,J0_VALUE,J1_VALUE,K0_XBAR_INVERSE,PI
    
    
    K0_BAR = 1.0D0
    
    K0BAR_SQUARE = K0_BAR*K0_BAR
    KOBAR_Y = K0_BAR*Y_BAR
    
    
   PI =  PROGRAM_CONSTANT%PI_CONSTANT
   
   
COMM_TERM = 2.0*DEXP( -KOBAR_Y )*PI
K0_XBAR = K0_BAR*XBAR

 CALL THIS%SPECIAL_FUNCTION%BesselJ0( K0_XBAR, J0_VALUE )
  CALL THIS%SPECIAL_FUNCTION%BesselJ1( K0_XBAR, J1_VALUE )   
    
  
    GREEN_1STHV(1) =   COMM_TERM*J0_VALUE
    GREEN_1STHV(2) = - K0_BAR*COMM_TERM*J1_VALUE
    GREEN_1STHV(3) = - K0_BAR*COMM_TERM*J0_VALUE   
    
    if(   PRESENT(GREEN_2NDHV)  )then
        
        K0_XBAR_INVERSE = 1.0/K0_XBAR
        GREEN_2NDHV( 1) = - K0BAR_SQUARE*COMM_TERM*( J0_VALUE - K0_XBAR_INVERSE*J1_VALUE )
        GREEN_2NDHV( 2) =   K0BAR_SQUARE*COMM_TERM*J1_VALUE 
        GREEN_2NDHV( 3) =   K0BAR_SQUARE*COMM_TERM*J0_VALUE 
        
        
    end if
    
  
    end subroutine CALCULATE_HV_GAUSSNONDIMENSION_IAMGE
    
    
    
    subroutine UPDATE_INFORMAITON_INFINITEGAUSS(THIS, WAVE_NUMBER, POSITION_FIELD, POSITION_SOURCE )    
    implicit NONE
    class( INFINITE_GREEN_GAUSS), intent( inout) ::  THIS
    real(8), dimension(:), intent( in )  ::  WAVE_NUMBER
    real(8), dimension(:), intent(in)  ::   POSITION_FIELD
    real(8),dimension(:),  intent(in)   ::   POSITION_SOURCE
    
    
       !----------------------LOCAL VARIABLES-------------------!
    
    real(8)  ::  DX, DY, DZ
    real(8)  :: VERTICAL_DISTANCE, HORIZONTAL_R, RADIUS_DISTANCE
 
    
    DX = POSITION_FIELD(1) - POSITION_SOURCE(1)
    DY = POSITION_FIELD(2) - POSITION_SOURCE(2)
    DZ = POSITION_FIELD(3) - POSITION_SOURCE(3)
    
    
    VERTICAL_DISTANCE = POSITION_FIELD(3) + POSITION_SOURCE(3) 
    
    HORIZONTAL_R =  DSQRT(  DX*DX + DY*DY )
    
    RADIUS_DISTANCE = DSQRT(   HORIZONTAL_R*HORIZONTAL_R +  DZ*DZ )
    
    
    !--------------------------------------UPDATE THE NONDIMENSION VALUE------------------------------------------------!  
   !--------------------------------------UPDATE THE NONDIMENSION VALUE------------------------------------------------! 
    THIS%WAVE_NUMBER =  WAVE_NUMBER(1)
    !--------------v= z+eta----------------!
    THIS%VERTICAL_DISTANCE_V = VERTICAL_DISTANCE  !---------------IMAGE POINTS-----------!
    !-----------------------h-------------------!
    THIS%HORIZONTAL_DISTANCE_R =  HORIZONTAL_R
    !---------------------r---------------------!
    THIS%DISTANCE_REAL_POINT   = RADIUS_DISTANCE    
    !----------------d----------------------!
    THIS%DISTANCE_IMAGE_POINT   = DSQRT(  THIS%HORIZONTAL_DISTANCE_R*THIS%HORIZONTAL_DISTANCE_R  + &
                                          THIS%VERTICAL_DISTANCE_V*THIS%VERTICAL_DISTANCE_V )
    
  
    !-----------------------------------NON-DIMENISON-------------------------------!    
    !-----------------------------------NON-DIMENISON-------------------------------!
    THIS%VERTICAL_DISTANCE_V =    WAVE_NUMBER(1)*THIS%VERTICAL_DISTANCE_V      !-----------------------v= z+eta----------------!
    THIS%HORIZONTAL_DISTANCE_R =  WAVE_NUMBER(1)*THIS%HORIZONTAL_DISTANCE_R    !-----------------------h-------------------!
    THIS%DISTANCE_REAL_POINT   =  WAVE_NUMBER(1)*THIS%DISTANCE_REAL_POINT      !---------------------r---------------------!
    THIS%DISTANCE_IMAGE_POINT  =  WAVE_NUMBER(1)*THIS%DISTANCE_IMAGE_POINT     !----------------d----------------------!
    
    
     !-----------------------------------NON-DIMENISON-------------------------------!
     !-----------------------------------NON-DIMENISON-------------------------------!
      if( DABS(THIS%HORIZONTAL_DISTANCE_R) > PROGRAM_CONSTANT%GLOBAL_TOLERANCE )then
        
     THIS%X_DIRECTION = DX/HORIZONTAL_R
     
     THIS%Y_DIRECTION = DY/HORIZONTAL_R
     
    else
        
        THIS%X_DIRECTION = 0.0D0
        THIS%Y_DIRECTION = 0.0D0
        
    end if
    
 
  
    !call THIS%UPDATE_INFORMAITON_INFINITE_TYPE2(   THIS%HORIZONTAL_DISTANCE_R, THIS%VERTICAL_DISTANCE_V, THIS%DISTANCE_IMAGE_POINT )  !-------------------------CALCULATE NONDIMENSION VARIABLES-----------------!
    
  
    
    
    end subroutine UPDATE_INFORMAITON_INFINITEGAUSS
    
    
    
    
    
    subroutine CALCUALTE_GAUSSLAGUERRE_HVFIXORDER(THIS, XBAR, YBAR, GREEN1STHV, GREEN2NDHV )
    implicit none
     class(INFINITE_GREEN_GAUSS), intent( in) :: THIS
     real(8), intent( in )::  XBAR, YBAR
     REAL(8), DIMENSION(3),intent( out )   ::  GREEN1STHV
     REAL(8), dimension(3), intent( out ) , optional::  GREEN2NDHV
     
     !-----------------------------LOCAL VARAIBLES-------------------------!
     
       integer  ::  II, JJ
       integer  :: DOF_INDEPENDENT
      real(8)   ::  XBAR_INVERSE, DBAR, DBAR_INVERSE, DBAR_CUBE_INVERSE, K0BAR, PARA_ALPHA_EXP, PARA_ALPHA
      real(8)   ::  K0_BAR, K0_XBAR, PARA_ALPHA_INVERSE,SCALOR_FACTOR,T_INPUT, K_INPUT, KR_INPUT, &
                    Y0_VALUE, Y1_VALUE, FUNCTION_VALUE, K0_INPUT, E0_EXPOINTEGAL
      real(8)   ::  GREEN_INDEPENDENT(2), H_VECTOR(2), Y_VECTOR(2),GREEN(6)
      real(8)   ::  J_VECTOR(4)
      
      
   
     
      H_VECTOR = 0.0D0
      Y_VECTOR = 0.0D0
      J_VECTOR = 0.0D0
      
         if(  DABS( XBAR ) <= PROGRAM_CONSTANT%GLOBAL_TOLERANCE )then
         
         XBAR_INVERSE = 1.0D0 / PROGRAM_CONSTANT%GLOBAL_TOLERANCE
         
     else
         
         XBAR_INVERSE = 1.0D0 / XBAR
         
         
     end if
      
      DBAR = SQRT(XBAR*XBAR + YBAR*YBAR )
      
      DBAR_INVERSE = 1.0/DBAR
      DBAR_CUBE_INVERSE = DBAR_INVERSE*DBAR_INVERSE*DBAR_INVERSE
      
      K0_BAR = 1.0
      PARA_ALPHA_EXP = YBAR
      PARA_ALPHA = YBAR
      
      if( XBAR > PARA_ALPHA )then
          
          PARA_ALPHA = XBAR
          
      end if
    
      PARA_ALPHA_INVERSE= 1.0/PARA_ALPHA
      SCALOR_FACTOR = 2.0*PARA_ALPHA_INVERSE
      
   
      K0_XBAR = K0_BAR*XBAR
      DOF_INDEPENDENT = 2
      
      
  
      
    if(ABS(YBAR)<= 1.0E-6  )then
        
        call THIS%SPECIAL_FUNCTION%BesselY0( XBAR, Y0_VALUE )
        call THIS%SPECIAL_FUNCTION%BesselY1( XBAR, Y1_VALUE )
           
      GREEN(1) = - PROGRAM_CONSTANT%PI_CONSTANT*Y0_VALUE
      GREEN(2) =   PROGRAM_CONSTANT%PI_CONSTANT*Y1_VALUE   !-----------------X-----------------//
      GREEN(3) =  -2.0D0/XBAR + PROGRAM_CONSTANT%PI_CONSTANT*Y0_VALUE  !-----------------Y-----------------//
      
 
				!------------------second-order derivatives-----------------------------------//

	 GREEN(4)  =  PROGRAM_CONSTANT%PI_CONSTANT * (Y0_VALUE - Y1_VALUE / XBAR)     !--------------XX--------------//
	 GREEN(5)  = 2.0D0/(XBAR* XBAR) -  PROGRAM_CONSTANT%PI_CONSTANT* Y1_VALUE   !--------------XY--------------//
	 GREEN(6)  = green(1)
        
    else  !-----------------------------REGULAR CASE----------------------------!
        
        
       GREEN_INDEPENDENT = 0.0D0
     !-----------------------------LOCAL VARIBLES------------------------------!
            do II = 1, THIS%GAUSS_LAGUERRE%NUMBER_POINTS!-------------------------LOOP OF GAUSS POINTS-------------------!
                
                
                     
                     
                     T_INPUT = THIS%GAUSS_LAGUERRE%SEEDS_POINT( II )
                     K_INPUT = PARA_ALPHA_INVERSE*T_INPUT
                     
                     KR_INPUT = K_INPUT*XBAR
                     
               call       THIS%SPECIAL_FUNCTION%BesselJ0( KR_INPUT, J_VECTOR(1)  )
               call       THIS%SPECIAL_FUNCTION%BesselJ1( KR_INPUT, J_VECTOR(2)  )
               
                               
               call       THIS%SPECIAL_FUNCTION%BesselJ0( K0_XBAR, J_VECTOR(3)  )
               call       THIS%SPECIAL_FUNCTION%BesselJ1( K0_XBAR, J_VECTOR(4)  )     
               
        
                 do JJ = 1, DOF_INDEPENDENT      
       
                     	FUNCTION_VALUE =  FUNCTION_COMBINATION_INDEPENDENT(THIS, K_INPUT, K0_BAR, XBAR,YBAR, PARA_ALPHA, T_INPUT, J_VECTOR, JJ);  ! green----------//
				    	GREEN_INDEPENDENT( JJ )  = GREEN_INDEPENDENT( JJ ) + SCALOR_FACTOR * FUNCTION_VALUE *THIS%GAUSS_LAGUERRE%WEIGHTS_POINT( II );
                  
                 end do   
                 
                 
            end do  !-------------------------LOOP OF GAUSS POINTS-------------------!
    
            
            
            K0_INPUT = PARA_ALPHA_EXP *K0_BAR
            CALL THIS%SPECIAL_FUNCTION%EXPONENT_INTEGRAL_E0_MODIFY(K0_INPUT, E0_EXPOINTEGAL )
            

            
            do JJ = 1, DOF_INDEPENDENT
                
                 FUNCTION_VALUE = FUNCTION_COMBINATION_GLAPART2_INDEPENDENT(THIS, K0_BAR, XBAR, J_VECTOR, PARA_ALPHA, JJ );  ! green----------//
			     GREEN_INDEPENDENT( JJ ) = GREEN_INDEPENDENT( JJ )  - 2.0 * FUNCTION_VALUE * E0_EXPOINTEGAL;     
                 
            end do
     
    end  if
    
 
    GREEN_INDEPENDENT(2) = 2.0D0*( 1.0D0 - YBAR*DBAR_INVERSE)*XBAR_INVERSE + GREEN_INDEPENDENT(2)
    
    
    
     
     GREEN1STHV = 0.0D0

     GREEN1STHV( 1 ) =   GREEN_INDEPENDENT(1)
	 GREEN1STHV( 2 ) =   GREEN_INDEPENDENT( 2 )
     GREEN1STHV( 3 ) = -2.0 / DBAR - GREEN1STHV( 1 )
     
     if( PRESENT(GREEN2NDHV)  )then
         
         
     		!-----------------second order derivatives--------------------------//
         
        GREEN2NDHV( 1) = - 2.0D0*YBAR*DBAR_CUBE_INVERSE - 2.0D0*DBAR_INVERSE -  GREEN1STHV(1) - GREEN1STHV(2)*XBAR_INVERSE
        GREEN2NDHV( 2 ) =   2.0d0*XBAR*DBAR_CUBE_INVERSE - 4.0D0*XBAR_INVERSE *( 1.0D0 - YBAR*DBAR_INVERSE) + GREEN1STHV(2)
		GREEN2NDHV( 3 ) = 2.0D0*YBAR*DBAR_CUBE_INVERSE + 2.0D0*DBAR_INVERSE +  GREEN1STHV( 1 )
		

 
        
       !green[3] = -2.0 * yBar * dBarCubeInverse - 2.0 * dBarInverse - green[0] - green[1] * xBarInverse;
       ! green[4] = 2.0 * xBar * dBarCubeInverse - 4.0 * xBarInverse * (1.0 - yBar * dBarInverse) + green[1];
        		!green[5] = 2.0 * yBar * dBarCubeInverse + 2.0 * dBarInverse + green[0];   
     end if

     
    end subroutine CALCUALTE_GAUSSLAGUERRE_HVFIXORDER
    
    
   
     subroutine CALCUALTE_GAUSSLEGENDRE_HVFIXORDER(THIS, XBAR, YBAR, GREEN1STHV, GREEN2NDHV )
    implicit none
     class(INFINITE_GREEN_GAUSS), intent( in) :: THIS
     real(8), intent( in )::  XBAR, YBAR
     REAL(8), DIMENSION(3),intent( out )   ::  GREEN1STHV
     REAL(8), DIMENSION(3), intent( out ) , optional::  GREEN2NDHV
     
     !-----------------------------LOCAL VARAIBLES-------------------------!
     real(8)  ::  XBAR_INVERSE, DBAR, DBAR_INVERSE, DBAR_CUBE_INVERSE
     real(8) :: A_VALUE, B_VALUE, Y0_VALUE, Y1_VALUE, H0_VALUE, H1_VALUE,   COMM_TERM, PI_CONSTANT, TWO_OVERPI,I1_INTEGRAL,I3_INTEGRAL
     real(8)   ::  GREEN_INDEPENDENT(2)
     
     
     if(  DABS( XBAR ) <= PROGRAM_CONSTANT%GLOBAL_TOLERANCE  )then
        
         
         XBAR_INVERSE = 1.0D0 / PROGRAM_CONSTANT%GLOBAL_TOLERANCE
         
     else
         
         XBAR_INVERSE = 1.0D0 / XBAR
              
     end if
     
     
     
     A_VALUE = 0.0D0
     B_VALUE = YBAR
     
     DBAR = DSQRT( XBAR*XBAR + YBAR*YBAR )
     DBAR_INVERSE = 1.0D0/DBAR
     DBAR_CUBE_INVERSE = DBAR_INVERSE*DBAR_INVERSE*DBAR_INVERSE
     
     
    
   CALL  THIS%SPECIAL_FUNCTION%BesselY0(XBAR, Y0_VALUE);
   CALL  THIS%SPECIAL_FUNCTION%BesselY1(XBAR, Y1_VALUE);
      
   CALL  THIS%SPECIAL_FUNCTION%StruveH0(XBAR, H0_VALUE );
   CALL  THIS%SPECIAL_FUNCTION%StruveH1(XBAR, H1_VALUE );
   

   COMM_TERM = EXP( -YBAR )
   PI_CONSTANT = PROGRAM_CONSTANT%PI_CONSTANT
   
 
            
    TWO_OVERPI = 2.0D0 / PI_CONSTANT
            
      
    I1_INTEGRAL = 0.0D0
    I3_INTEGRAL = 0.0D0
    
    
    if( DABS(YBAR) > 1.0E-6 )THEN
        
      I1_INTEGRAL =  GAUSSLEGENDRE_INTEGRATION( THIS, A_VALUE, B_VALUE, XBAR, YBAR, 1 )
      I3_INTEGRAL =  GAUSSLEGENDRE_INTEGRATION( THIS, A_VALUE, B_VALUE, XBAR, YBAR, 2 )
       
    end if
    
    
    
    
    
    GREEN_INDEPENDENT( 1 )  = -  PI_CONSTANT * COMM_TERM * ( H0_VALUE + Y0_VALUE ) - I1_INTEGRAL                       !----------------- F(X,Y)-----------------//
    GREEN_INDEPENDENT( 2 )  = -  PI_CONSTANT * COMM_TERM * (TWO_OVERPI - H1_VALUE - Y1_VALUE ) + XBAR * I3_INTEGRAL!--------------- DF(X,Y)/DX----------------//
     
    
    
     GREEN1STHV( 1 ) =   GREEN_INDEPENDENT(1)
	 GREEN1STHV( 2 ) =   GREEN_INDEPENDENT( 2 )
     GREEN1STHV( 3 ) = -2.0 / DBAR - GREEN1STHV( 1 )
     
     if( PRESENT(GREEN2NDHV)  )then
         
         
     		!-----------------second order derivatives--------------------------//
         
        GREEN2NDHV( 1) = - 2.0D0*YBAR*DBAR_CUBE_INVERSE - 2.0D0*DBAR_INVERSE -  GREEN1STHV(1) - GREEN1STHV(2)*XBAR_INVERSE
        GREEN2NDHV( 2 ) =   2.0d0*XBAR*DBAR_CUBE_INVERSE - 4.0D0*XBAR_INVERSE *( 1.0D0 - YBAR*DBAR_INVERSE) + GREEN1STHV(2)
		GREEN2NDHV( 3 ) = 2.0D0*YBAR*DBAR_CUBE_INVERSE + 2.0D0*DBAR_INVERSE +  GREEN1STHV( 1 )
		

 
     end if
        
 

    
     
     end subroutine CALCUALTE_GAUSSLEGENDRE_HVFIXORDER 
     
   subroutine CALCUALTE_GAUSSLEGENDRE_HVADAPTIVE(THIS, XBAR, YBAR, GREEN1STHV, GREEN2NDHV )
    implicit none
     class(INFINITE_GREEN_GAUSS), intent( in) :: THIS
     real(8), intent( in )::  XBAR, YBAR
     REAL(8), DIMENSION(3),intent( out )   ::  GREEN1STHV
     REAL(8), DIMENSION(3), intent( out ) , optional::  GREEN2NDHV
     
     !-----------------------------LOCAL VARAIBLES-------------------------!
     real(8)  ::  XBAR_INVERSE, DBAR, DBAR_INVERSE, DBAR_CUBE_INVERSE
     real(8) :: A_VALUE, B_VALUE, Y0_VALUE, Y1_VALUE, H0_VALUE, H1_VALUE,   COMM_TERM, PI_CONSTANT, TWO_OVERPI,I1_INTEGRAL,I3_INTEGRAL,TOLERANCE_INPUT
     real(8)   ::  GREEN_INDEPENDENT(2)
     
     
     if(  DABS( XBAR ) <= PROGRAM_CONSTANT%GLOBAL_TOLERANCE  )then
        
         
         XBAR_INVERSE = 1.0D0 / PROGRAM_CONSTANT%GLOBAL_TOLERANCE
         
     else
         
         XBAR_INVERSE = 1.0D0 / XBAR
              
     end if
     
     
     
     A_VALUE = 0.0D0
     B_VALUE = YBAR
     
     DBAR = DSQRT( XBAR*XBAR + YBAR*YBAR )
     DBAR_INVERSE = 1.0D0/DBAR
     DBAR_CUBE_INVERSE = DBAR_INVERSE*DBAR_INVERSE*DBAR_INVERSE
     
     
    
   CALL  THIS%SPECIAL_FUNCTION%BesselY0(XBAR, Y0_VALUE);
   CALL  THIS%SPECIAL_FUNCTION%BesselY1(XBAR, Y1_VALUE);
      
   CALL  THIS%SPECIAL_FUNCTION%StruveH0(XBAR, H0_VALUE );
   CALL  THIS%SPECIAL_FUNCTION%StruveH1(XBAR, H1_VALUE );
   

   COMM_TERM = EXP( -YBAR )
   PI_CONSTANT = PROGRAM_CONSTANT%PI_CONSTANT
   
 
            
    TWO_OVERPI = 2.0D0 / PI_CONSTANT
            
      
    I1_INTEGRAL = 0.0D0
    I3_INTEGRAL = 0.0D0
    
    TOLERANCE_INPUT = PROGRAM_CONSTANT%GLOBAL_TOLERANCE
    
    if( DABS(YBAR) > 1.0E-6 )THEN
        
      I1_INTEGRAL =  ADAPTIVE_GAUSSLEGENDRE_INTEGRATION( THIS, A_VALUE, B_VALUE, XBAR, YBAR, 1, TOLERANCE_INPUT )
      I3_INTEGRAL =  ADAPTIVE_GAUSSLEGENDRE_INTEGRATION( THIS, A_VALUE, B_VALUE, XBAR, YBAR, 2, TOLERANCE_INPUT )
       
    end if
    
    
    
    
    
    GREEN_INDEPENDENT( 1 )  = -  PI_CONSTANT * COMM_TERM * ( H0_VALUE + Y0_VALUE ) - I1_INTEGRAL                       !----------------- F(X,Y)-----------------//
    GREEN_INDEPENDENT( 2 )  = -  PI_CONSTANT * COMM_TERM * (TWO_OVERPI - H1_VALUE - Y1_VALUE ) + XBAR * I3_INTEGRAL!--------------- DF(X,Y)/DX----------------//
     
    
    
     GREEN1STHV( 1 ) =   GREEN_INDEPENDENT(1)
	 GREEN1STHV( 2 ) =   GREEN_INDEPENDENT( 2 )
     GREEN1STHV( 3 ) = -2.0 / DBAR - GREEN1STHV( 1 )
     
     if( PRESENT(GREEN2NDHV)  )then
         
         
     		!-----------------second order derivatives--------------------------//
         
        GREEN2NDHV( 1) = - 2.0D0*YBAR*DBAR_CUBE_INVERSE - 2.0D0*DBAR_INVERSE -  GREEN1STHV(1) - GREEN1STHV(2)*XBAR_INVERSE
        GREEN2NDHV( 2 ) =   2.0d0*XBAR*DBAR_CUBE_INVERSE - 4.0D0*XBAR_INVERSE *( 1.0D0 - YBAR*DBAR_INVERSE) + GREEN1STHV(2)
		GREEN2NDHV( 3 ) = 2.0D0*YBAR*DBAR_CUBE_INVERSE + 2.0D0*DBAR_INVERSE +  GREEN1STHV( 1 )
		

 
     end if
        
 
    
    
     
   end subroutine CALCUALTE_GAUSSLEGENDRE_HVADAPTIVE   
   
   
     
     FUNCTION GAUSSLEGENDRE_INTEGRATION( THIS, A_VALUE, B_VALUE, XBAR, YBAR, SWITCH_FLAG ) result( FUNCTION_VALUE )
     implicit none
     class(INFINITE_GREEN_GAUSS ), intent(in) :: THIS
     
    real(8), intent( in )  :: A_VALUE, B_VALUE, XBAR, YBAR
    integer, intent( in )  :: SWITCH_FLAG
     real(8)  ::FUNCTION_VALUE
     
     !-------------------LOCAL VARIABLES-----------------------!
     integer   ::  JJ
     real(8)  :: K_INPUT, SCALOR, TEMP_VALUE
     
     
     FUNCTION_VALUE = 0.0D0
     
     SCALOR = 0.50D0*( B_VALUE - A_VALUE )
     
     
     do JJ = 1, THIS%GAUSS_LEGENDRE%NUMBER_POINTS    !
         
         K_INPUT = 0.50D0*( B_VALUE + A_VALUE ) + SCALOR* THIS%GAUSS_LEGENDRE%SEEDS_POINT( JJ )
         
         select case( SWITCH_FLAG )          
         case(1)
             
               TEMP_VALUE = FUNCTION_GREEN_I1_MODIFY(THIS, K_INPUT, XBAR, YBAR )   ! green----------//
               
         case(2)
             
               TEMP_VALUE = FUNCTION_GREEN_I2_MODIFY(THIS, K_INPUT, XBAR, YBAR )   ! green----------//
               
         end select 
         
         
                 
		  FUNCTION_VALUE = FUNCTION_VALUE  + SCALOR*TEMP_VALUE*THIS%GAUSS_LEGENDRE%WEIGHTS_POINT( JJ )
         
         
     end do
     
     
         
     
     
     end FUNCTION GAUSSLEGENDRE_INTEGRATION
     
     
     
    
    subroutine ALLOCATE_REQUIRED_FUNCTION(  THIS, GAUSS_INT_FLAG, NUMBER_GAUSS_SEEDS  )
     implicit none
    class(INFINITE_GREEN_GAUSS), intent( inout ) :: THIS
    
    integer, intent( in ),optional ::  GAUSS_INT_FLAG
    integer, intent( in ),optional ::  NUMBER_GAUSS_SEEDS
    
    !--------------------------------LOCAL VARAIBLES------------------------!
    integer  ::  ALLOCATE_ARRAY_FLAG
    
    
    if(PRESENT(GAUSS_INT_FLAG))then
        
        THIS%GAUSS_TYPE_FLAG = GAUSS_INT_FLAG
        
    end if
    
    if(PRESENT(NUMBER_GAUSS_SEEDS))then
        
        THIS%NUMBER_GAUSS_SEEDS = NUMBER_GAUSS_SEEDS
    end if
    
    
    allocate(THIS%SPECIAL_FUNCTION, stat = ALLOCATE_ARRAY_FLAG )
    
            if( ALLOCATE_ARRAY_FLAG /= 0)then
             write(*,*) "ERROR IN ALLOCATING GAUSS LAGUERRE METHOD INSIDE ALLOCATE_REQUIRED_FUNCTION SURBOUTINE"
             PAUSE
            end if
            
            
    select case(THIS%GAUSS_TYPE_FLAG)
    case (1)
        
         allocate( THIS%GAUSS_LAGUERRE , stat =  ALLOCATE_ARRAY_FLAG )
         
         if( ALLOCATE_ARRAY_FLAG /= 0)then
             write(*,*) "ERROR IN ALLOCATING GAUSS LAGUERRE METHOD INSIDE ALLOCATE_REQUIRED_FUNCTION SURBOUTINE"
             PAUSE
         end if
         
         call THIS%GAUSS_LAGUERRE%ALLCOATE_ARRAY( THIS%NUMBER_GAUSS_SEEDS )
         call THIS%GAUSS_LAGUERRE%CALCUATE_SEEDS_WEIGHTS
         
         
    case (2,3) 
 
              allocate( THIS%GAUSS_LEGENDRE , stat =  ALLOCATE_ARRAY_FLAG )
         
         if( ALLOCATE_ARRAY_FLAG /= 0)then
             write(*,*) "ERROR IN ALLOCATING GAUSS LAGUERRE METHOD INSIDE ALLOCATE_REQUIRED_FUNCTION SURBOUTINE"
             PAUSE
         end if
          call THIS%GAUSS_LEGENDRE%ALLCOATE_ARRAY( THIS%NUMBER_GAUSS_SEEDS )
         call THIS%GAUSS_LEGENDRE%CALCUATE_SEEDS_WEIGHTS   
 
    
    end select 
    
    
    end subroutine ALLOCATE_REQUIRED_FUNCTION
    
    FUNCTION FUNCTION_COMBINATION_INDEPENDENT( THIS, K_INPUT, K0_BAR, R_INPUT, V_INPUT,PARA_ALPHA,T_INPUT, J0J1_VECTOR, SWITCH_OPTION_FLAG) RESULT( FUNCTION_VALUE )
   implicit none
    class(INFINITE_GREEN_GAUSS), intent( IN )     ::  THIS
    real(8), intent( in  )     ::   K_INPUT, K0_BAR, R_INPUT, V_INPUT,PARA_ALPHA,T_INPUT 
    real(8), dimension(:), intent( in) :: J0J1_VECTOR
    integer, intent( in )      ::   SWITCH_OPTION_FLAG
    REAL(8)   ::  FUNCTION_VALUE
    !----------------------LOCAL VARIABLES-----------------!

    
    REAL(8)  ::  FUNCTION_TERM1, FUNCTION_TERM2, TEMP_VALUE
    REAL(8)  ::  DENOMINATOR1, DENOMINATOR2 ,COMM_TERM
    
    
    TEMP_VALUE = K_INPUT - K0_BAR   !------k-k0------------------!  
  
    COMM_TERM = - (V_INPUT/PARA_ALPHA - 1.0D0 )*T_INPUT
    COMM_TERM = DEXP(COMM_TERM)
    
 
       
       
       
   select case( SWITCH_OPTION_FLAG)
   case(1)  !----------------------GREEN FUNCTION-------------!
       
          FUNCTION_TERM1 = FUNCTION_GREEN_I1( THIS,  K_INPUT, R_INPUT, J0J1_VECTOR(1), J0J1_VECTOR(2)   )  !----f_prime(1)----------!
          FUNCTION_TERM2 = FUNCTION_GREEN_I1( THIS,  K0_BAR, R_INPUT, J0J1_VECTOR(3), J0J1_VECTOR(4)  )         !----f(1)----------!

          
   case(2)!--------------------------GREEN FUNCTION DR -----------------!
       
          FUNCTION_TERM1 = FUNCTION_GREEN_I2( THIS, K_INPUT, R_INPUT, J0J1_VECTOR(1), J0J1_VECTOR(2) )  !----f_prime(1)----------!
          FUNCTION_TERM2 = FUNCTION_GREEN_I2( THIS, K0_BAR, R_INPUT, J0J1_VECTOR(3), J0J1_VECTOR(4) )         !----f(1)----------!    
       
   
   end select 
   
    DENOMINATOR1 = FUNCTION_G( THIS, K_INPUT)   !-------------INPUT AS  K---------------
    DENOMINATOR2 = FUNCTION_G1ST_DERIVATIVE(THIS, K0_BAR) 
    
     
     TEMP_VALUE = 1.0/TEMP_VALUE
     
     
    FUNCTION_TERM1 = FUNCTION_TERM1/DENOMINATOR1 
    FUNCTION_TERM2 = TEMP_VALUE*FUNCTION_TERM2/DENOMINATOR2 
    
   
    
    FUNCTION_VALUE  = FUNCTION_TERM1 -  FUNCTION_TERM2    
      FUNCTION_VALUE = FUNCTION_VALUE*  COMM_TERM
 
    
    
    end function  FUNCTION_COMBINATION_INDEPENDENT
    
    
 
      FUNCTION FUNCTION_COMBINATION_GLAPART2_INDEPENDENT( THIS,  K0_BAR, R_INPUT,    J0J1_VECTOR, PARA_ALPHA, SWITCH_OPTION_FLAG) RESULT( FUNCTION_VALUE )
    implicit none
      class(INFINITE_GREEN_GAUSS), intent( IN )     ::  THIS
    real(8), intent( in  )     ::     K0_BAR, R_INPUT,  PARA_ALPHA   
    real(8), dimension(:), intent( in) :: J0J1_VECTOR
    integer, intent( in )      ::   SWITCH_OPTION_FLAG
    REAL(8)   ::  FUNCTION_VALUE
    !----------------------LOCAL VARIABLES-----------------!

    
    REAL(8)  ::  FUNCTION_TERM1 
    REAL(8)  ::  DENOMINATOR1 
    
    
   
   select case( SWITCH_OPTION_FLAG)
   case(1)  !----------------------GREEN FUNCTION-------------!
       
          FUNCTION_TERM1 = FUNCTION_GREEN_I1( THIS,  K0_BAR, R_INPUT, J0J1_VECTOR(3), J0J1_VECTOR(4)   )  !----f_prime(1)----------!
          
   case(2)!--------------------------GREEN FUNCTION DR -----------------!
       
          FUNCTION_TERM1 = FUNCTION_GREEN_I2( THIS, K0_BAR, R_INPUT, J0J1_VECTOR(3), J0J1_VECTOR(4) )  !----f_prime(1)----------!

   end select 
   
     DENOMINATOR1 = FUNCTION_G1ST_DERIVATIVE(THIS, K0_BAR) 
    
  
     
    FUNCTION_VALUE = FUNCTION_TERM1/DENOMINATOR1 
 
   
    end function  FUNCTION_COMBINATION_GLAPART2_INDEPENDENT
    
    
 
    
    
    FUNCTION FUNCTION_G( THIS, K_INPUT  ) RESULT( FUNCTION_VALUE )
   implicit none
    class(INFINITE_GREEN_GAUSS), intent( IN )     ::  THIS
    real(8), intent( in  )     ::   K_INPUT 
  
    REAL(8)   ::  FUNCTION_VALUE
    !----------------------LOCAL VARIABLES-----------------!

     
        FUNCTION_VALUE = K_INPUT - 1.0D0
 
    
    
    end function  FUNCTION_G 
    
    FUNCTION FUNCTION_G1ST_DERIVATIVE( THIS, K_INPUT  ) RESULT( FUNCTION_VALUE )
   class(INFINITE_GREEN_GAUSS), intent( IN )     ::  THIS
    real(8), intent( in  )     ::   K_INPUT 
  
    REAL(8)   ::  FUNCTION_VALUE
    !----------------------LOCAL VARIABLES-----------------!

     
        FUNCTION_VALUE =  1.0D0
 
    
    
    end function  FUNCTION_G1ST_DERIVATIVE     
    
    
    
    FUNCTION FUNCTION_GREEN_I1( THIS, K_INPUT, R_INPUT, J0_VALUE, J1_VALUE  ) RESULT( FUNCTION_VALUE )
   implicit none
    class(INFINITE_GREEN_GAUSS), intent( IN )     ::  THIS
    real(8), intent( in  )     ::   K_INPUT, R_INPUT, J0_VALUE, J1_VALUE 
  
    REAL(8)   ::  FUNCTION_VALUE
    !----------------------LOCAL VARIABLES-----------------!

     
        FUNCTION_VALUE = J0_VALUE
 
    
    
    end function  FUNCTION_GREEN_I1 
    
        FUNCTION FUNCTION_GREEN_I2( THIS, K_INPUT, R_INPUT, J0_VALUE, J1_VALUE  ) RESULT( FUNCTION_VALUE )
    implicit none
        class(INFINITE_GREEN_GAUSS), intent( IN )     ::  THIS
    real(8), intent( in  )     ::   K_INPUT, R_INPUT, J0_VALUE, J1_VALUE 
  
    REAL(8)   ::  FUNCTION_VALUE
    !----------------------LOCAL VARIABLES-----------------!

     
        FUNCTION_VALUE = J1_VALUE
 
    
    
        end function  FUNCTION_GREEN_I2 
        
        
        
   FUNCTION FUNCTION_GREEN_I1_MODIFY( THIS, K_INPUT, XBAR , YBAR ) RESULT( FUNCTION_VALUE )
    implicit none
        class(INFINITE_GREEN_GAUSS), intent( IN )     ::  THIS
    real(8), intent( in  )     ::   K_INPUT, XBAR , YBAR
  
    REAL(8)   ::  FUNCTION_VALUE
    !----------------------LOCAL VARIABLES-----------------!

    real(8) :: TEMP1_VALUE, TEMP2_VALUE
     
     TEMP1_VALUE = DEXP( K_INPUT - YBAR )
     TEMP2_VALUE = DSQRT(XBAR*XBAR + K_INPUT*K_INPUT )
 
    TEMP2_VALUE = 2.0D0/TEMP2_VALUE
    FUNCTION_VALUE = TEMP1_VALUE*TEMP2_VALUE
    
    
         end function  FUNCTION_GREEN_I1_MODIFY 
    
         
   FUNCTION FUNCTION_GREEN_I2_MODIFY( THIS, K_INPUT, XBAR , YBAR ) RESULT( FUNCTION_VALUE )
    implicit none
   class(INFINITE_GREEN_GAUSS), intent( IN )     ::  THIS
    real(8), intent( in  )     ::   K_INPUT, XBAR , YBAR
  
    REAL(8)   ::  FUNCTION_VALUE
    !----------------------LOCAL VARIABLES-----------------!

    real(8) :: TEMP1_VALUE, TEMP2_VALUE
     
     TEMP1_VALUE = DEXP( K_INPUT - YBAR )
     TEMP2_VALUE =  XBAR*XBAR + K_INPUT*K_INPUT  
    TEMP2_VALUE = TEMP2_VALUE**(1.5)
 
    TEMP2_VALUE = 2.0D0/TEMP2_VALUE
    FUNCTION_VALUE = TEMP1_VALUE*TEMP2_VALUE
    
    
   end function  FUNCTION_GREEN_I2_MODIFY 
   
   
   
   
   FUNCTION ADAPTIVE_GAUSSLEGENDRE_INTEGRATION(THIS, A_VALUE, B_VALUE, XBAR, YBAR, functionFlag, tol) result(integral)

        implicit none
      class(INFINITE_GREEN_GAUSS), intent(in) :: THIS
        real(8), intent(in) :: A_VALUE, B_VALUE
        real(8), intent(in) :: XBAR, YBAR
        integer, intent(in) :: functionFlag
        real(8), intent(in) :: tol

        real(8) :: INTEGRAL

        integer, parameter :: maxStack = 100
        integer, parameter :: maxLevel = 30

        type(ADAPTIVE_INTERVAL) :: STACK(100)
        type(ADAPTIVE_INTERVAL) :: current

        integer :: TOP
        real(8) :: LEFT, RIGHT, MIDDLE
        real(8) :: iWhole, iLeft, iRight, iTwo
        real(8) :: error

        INTEGRAL = 0.0d0
        TOP = 0

        ! Push initial interval
        TOP = TOP + 1
        STACK(TOP) = ADAPTIVE_INTERVAL(A_VALUE, B_VALUE, tol, 0)

        do while (TOP > 0)

            ! Pop interval
            current = STACK( TOP )
            TOP = TOP - 1

            LEFT  = current%A_VALUE
            RIGHT = current%B_VALUE
            MIDDLE   = 0.5d0 * (LEFT + RIGHT)

            iWhole = GAUSSLEGENDRE_INTEGRATION(THIS, LEFT, RIGHT, XBAR, YBAR, functionFlag)
            iLeft  = GAUSSLEGENDRE_INTEGRATION(THIS, LEFT, MIDDLE,   XBAR, YBAR, functionFlag)
            iRight = GAUSSLEGENDRE_INTEGRATION(THIS, MIDDLE,  RIGHT, XBAR, YBAR, functionFlag)

            iTwo = iLeft + iRight
            error = abs(iTwo - iWhole)

            if (error < current%tol .or. current%level >= maxLevel) then

                INTEGRAL = INTEGRAL + iTwo

            else

                if (TOP + 2 <= maxStack) then

                    TOP = TOP + 1
                    STACK(TOP) = ADAPTIVE_INTERVAL(LEFT, MIDDLE, 0.5d0 * current%tol, current%level + 1)

                    TOP = TOP + 1
                    STACK(TOP) = ADAPTIVE_INTERVAL(MIDDLE, RIGHT, 0.5d0 * current%tol, current%level + 1)

                else

                    INTEGRAL = INTEGRAL + iTwo

                end if

            end if

        end do

   end function ADAPTIVE_GAUSSLEGENDRE_INTEGRATION 
   
   
   
   
   
   
    end module INFINITE_DEPTH_GREEN_MODULE_GAUSS