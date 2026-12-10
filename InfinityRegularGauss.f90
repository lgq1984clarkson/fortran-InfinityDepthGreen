module INFINITE_DEPTH_GREEN_MODULE_GAUSS
    
    use BASIC_GREENFUNCTION_MODULE
    use polynominal_module
    use special_function_module
    USE MODEL_CONSTANT_PARAMTERS
    use GAUSS_LAGUREE_MODULE
    use GAUSS_LEDENDRE_MODULE
     use, intrinsic :: ieee_arithmetic
  implicit none
  
  !--- FIX: h is replaced by H_SMALL only when |h| <= H_SMALL (h = 0 guard).
  !--- Before, the guard used PROGRAM_CONSTANT%GLOBAL_TOLERANCE: with a value of
  !--- 1.0E-3 the grid point h = 0.001 was replaced by a slightly different h.
  real(8), parameter, private :: H_SMALL = 1.0D-8
 
    
    type, EXTENDS(  BASIC_GREEN_FREESURFACE  )   :: INFINITE_GREEN_GAUSS
        
     INTEGER      ::   GAUSS_TYPE_FLAG = 3    !------------------DEFAULT GAUSS LAGUERRE METHOD
     integer      ::   NUMBER_GAUSS_SEEDS = 125
     real(8)      ::   WAVE_NUMBER
      real(8)      ::   TOLERANCE = -1.0D0   !--- <= 0: use PROGRAM_CONSTANT%GLOBAL_TOLERANCE ---!
     CLASS(SPECIAL_FUNCITON_TYPE), allocatable   ::   SPECIAL_FUNCTION
     class(GAUSS_LEGENDRE_TYPE),   allocatable   ::   GAUSS_LEGENDRE
     class(GAUSS_LAGUERRE_TYPE),   allocatable   ::   GAUSS_LAGUERRE
        
    contains
    
     procedure  ::   ALLOCATE_REQUIRED_FUNCTION
     procedure  ::   UPDATE_FILED_SOURCE_INFORMATION  =>  UPDATE_INFORMAITON_INFINITEGAUSS
     procedure  ::   CALCULATE_GF  =>  CALCULATE_GF_INFINITE   !-------------FEILD AND FIELD---------!
     procedure  ::   CALCULATE_GF_FIELDSOURCE  =>  CALCULATE_GF_INFINITE_FIELDSOURCE  !-------FIELD AND SOURCE----------!
     procedure  ::   CALCULATE_GF_SOURCE  =>  CALCULATE_GF_INFINITE_SOURCESOURCE !-------SOURCE AND SOURCE----------!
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
    
    
      subroutine CALCULATE_GF_INFINITE( THIS, SINGULARITY_FLAG, GREEN_1ST, GREEN_2ND )     !-------------------------DIMENSION VALUE----------------------!
    implicit none
    class( INFINITE_GREEN_GAUSS ), intent( inout) ::  THIS
    integer, intent( in ) ::  SINGULARITY_FLAG
    COMPLEX*16, dimension(:), intent(OUT)  ::   GREEN_1ST
    COMPLEX*16, dimension(:), intent(OUT), optional ::     GREEN_2ND
     
     
     
   !--------------------------LOCAL VARIABLES-----------------------!
    integer       ::   METHOD_OPTION, II
    real(8)       ::   ONEVOERD_TEMP,ONEVOERD_CUBE_TEMP,ONEOVERH_TEMP 
    real(8)       ::   SCALE, SCALE_SQUARE, SCALE_CUBE 
    complex*16    ::   GFREESURFACE_WAVE,GFREESURFACE_WAVE_H,GFREESURFACE_WAVE_V
    logical     ::   BAD1ST(4), BAD2ND(6)
 
     complex*16  ::   GFREESURFACE_WAVE_HH, GFREESURFACE_WAVE_HV,GFREESURFACE_WAVE_VV, &
                      GFREESURFACE_WAVE_XX, GFREESURFACE_WAVE_XY, GFREESURFACE_WAVE_XZ, &
                      GFREESURFACE_WAVE_YY, GFREESURFACE_WAVE_YZ, GFREESURFACE_WAVE_ZZ
 
     complex*16, dimension(3)  ::  GREEN_RESULT_1ST, GREEN_RESULT_2ND
     
     
     
     GREEN_RESULT_1ST(:) =  CMPLX( 0.0D0, 0.0D0, KIND = 8 )
     GREEN_RESULT_2ND(:) =  CMPLX( 0.0D0, 0.0D0, KIND = 8 )
     
     
     
    GREEN_1ST(:) = CMPLX( 0.0D0, 0.0D0, KIND = 8 )
   
    
     ONEVOERD_TEMP = 1.0D0/THIS%DISTANCE_IMAGE_POINT    !-----------------WHERE TO UPDDATE THIS THIS%DISTANCE_IMAGE_POINT 
     ONEVOERD_CUBE_TEMP = ONEVOERD_TEMP*ONEVOERD_TEMP*ONEVOERD_TEMP

 
    
    SCALE        = THIS%WAVE_NUMBER  
    SCALE_SQUARE = THIS%WAVE_NUMBER*THIS%WAVE_NUMBER
    
      if ( PRESENT( GREEN_2ND ) )then
          
           call THIS%CALCULATE_GF_HORIZONTAL_SEPERATE( THIS%HORIZONTAL_DISTANCE_R,  THIS%VERTICAL_DISTANCE_V, THIS%DISTANCE_IMAGE_POINT , GREEN_RESULT_1ST, GREEN_RESULT_2ND )   !------------------HORIZONTAL COORDIANTE RESULTS------------------------!
           
      else
          
           call THIS%CALCULATE_GF_HORIZONTAL_SEPERATE( THIS%HORIZONTAL_DISTANCE_R,  THIS%VERTICAL_DISTANCE_V, THIS%DISTANCE_IMAGE_POINT , GREEN_RESULT_1ST  )   !------------------HORIZONTAL COORDIANTE RESULTS------------------------!
          
      end if
      
   
!-------------------------------TRANSFER FROM HV_COORDIANE FRAME TO CARTESAN FROME---------------------!
      !---------------------DIMENSIONAL VALUE-----------------------------------------!
    
    GREEN_1ST(1) =   SCALE*GREEN_RESULT_1ST( 1 )                          !-----------------GREEEN FUNCTION ITSELFT--------!   
    GREEN_1ST(2) =   SCALE_SQUARE*THIS%X_DIRECTION*GREEN_RESULT_1ST( 2 )  !-------GRADIENT OF GREEN FUNCTION--X DIRECTION---!
    GREEN_1ST(3) =   SCALE_SQUARE*THIS%Y_DIRECTION*GREEN_RESULT_1ST( 2 )  !-------GRADIENT OF GREEN FUNCTION--Y DIRECTION---!
    GREEN_1ST(4) =   SCALE_SQUARE*GREEN_RESULT_1ST( 3 )                   !-------GRADIENT OF GREEN FUNCTION--Z DIRECTION---!
    
     bad1ST = ieee_is_nan( real( GREEN_1ST)   )   ! elemental
 
  if (any(bad1ST)) then
   !  WRITE(*,*)  'Number of NaN elements:', count(bad)
     do II = 1, 4    
        if (bad1ST(II))then
            WRITE(*,*)   'NaN at index', II,   '  value =', real( GREEN_1ST(II )  )      
            
        end if
    
       END DO
  
  end if
 
  
  
    if ( PRESENT( GREEN_2ND ) )then
        
           GREEN_2ND(:) = CMPLX( 0.0D0, 0.0D0, KIND = 8 )
        
           
           
       if( DABS(THIS%HORIZONTAL_DISTANCE_R) > PROGRAM_CONSTANT%GLOBAL_TOLERANCE )then
           
     ONEOVERH_TEMP = 1.0D0/THIS%HORIZONTAL_DISTANCE_R

    
       !------------------------------Second-order derivatives of the GHH, GHV, GVV--------------------!       
        SCALE_CUBE = SCALE*SCALE_SQUARE       
   !     HORIZONTAL_TEMP = 1.0D0/THIS%HORIZONTAL_DISTANCE_R
 
        
        GFREESURFACE_WAVE_XX =  THIS%X_DIRECTION*THIS%X_DIRECTION*GREEN_RESULT_2ND( 1)  + THIS%Y_DIRECTION*THIS%Y_DIRECTION*ONEOVERH_TEMP*GREEN_RESULT_1ST( 2 )
        GFREESURFACE_WAVE_XY =  THIS%X_DIRECTION*THIS%Y_DIRECTION*( GREEN_RESULT_2ND(1)  - ONEOVERH_TEMP*GREEN_RESULT_1ST( 2 ) )
        GFREESURFACE_WAVE_XZ =  THIS%X_DIRECTION*GREEN_RESULT_2ND( 2)

        GFREESURFACE_WAVE_YY =  THIS%Y_DIRECTION*THIS%Y_DIRECTION*GREEN_RESULT_2ND(1) + THIS%X_DIRECTION*THIS%X_DIRECTION*ONEOVERH_TEMP*GREEN_RESULT_1ST( 2 )
        GFREESURFACE_WAVE_YZ =  THIS%Y_DIRECTION*GREEN_RESULT_2ND( 2)
 
        GFREESURFACE_WAVE_ZZ = GREEN_RESULT_2ND( 3 )
       
        
        GREEN_2ND(1) =  SCALE_CUBE*GFREESURFACE_WAVE_XX
        GREEN_2ND(2) =  SCALE_CUBE*GFREESURFACE_WAVE_XY
        GREEN_2ND(3) =  SCALE_CUBE*GFREESURFACE_WAVE_XZ
        GREEN_2ND(4) =  SCALE_CUBE*GFREESURFACE_WAVE_YY
        GREEN_2ND(5) =  SCALE_CUBE*GFREESURFACE_WAVE_YZ
        GREEN_2ND(6) =  SCALE_CUBE*GFREESURFACE_WAVE_ZZ    
 
       
        ELSE
       
         !------------------------------Second-order derivatives of the GHH, GHV, GVV--------------------!       
        SCALE_CUBE = SCALE*SCALE_SQUARE       
   
        
        !--- FIX: +2/d (same G_vv formula as the Gauss routines, v_tilde = VERTICAL_DISTANCE_V) ---!
        GFREESURFACE_WAVE_VV = 2.0D0*THIS%VERTICAL_DISTANCE_V*ONEVOERD_CUBE_TEMP + &
                               2.0D0*ONEVOERD_TEMP + GREEN_RESULT_1ST(1)
        
        
   !     GFREESURFACE_WAVE_XX  =  CMPLX( 0.0D0, 0.0D0, KIND = 8 )
        GFREESURFACE_WAVE_XX  = -0.5D0*GFREESURFACE_WAVE_VV
        GFREESURFACE_WAVE_XY  =  CMPLX( 0.0D0, 0.0D0, KIND = 8 )
        GFREESURFACE_WAVE_XZ  =  CMPLX( 0.0D0, 0.0D0, KIND = 8 )
    !   GFREESURFACE_WAVE_YY   =  CMPLX( 0.0D0, 0.0D0, KIND = 8 )
       GFREESURFACE_WAVE_YY  = -0.5D0*GFREESURFACE_WAVE_VV
       GFREESURFACE_WAVE_YZ   =  CMPLX( 0.0D0, 0.0D0, KIND = 8 )
       
       GFREESURFACE_WAVE_ZZ = GFREESURFACE_WAVE_VV
       
        
        GREEN_2ND(1) =  SCALE_CUBE*GFREESURFACE_WAVE_XX
        GREEN_2ND(2) =  SCALE_CUBE*GFREESURFACE_WAVE_XY
        GREEN_2ND(3) =  SCALE_CUBE*GFREESURFACE_WAVE_XZ
        GREEN_2ND(4) =  SCALE_CUBE*GFREESURFACE_WAVE_YY
        GREEN_2ND(5) =  SCALE_CUBE*GFREESURFACE_WAVE_YZ
        GREEN_2ND(6) =  SCALE_CUBE*GFREESURFACE_WAVE_ZZ    
       
        end if
        
        
         bad2ND = ieee_is_nan(real( GREEN_2ND)   )   ! elemental
 
  if (any(bad2ND)) then
   !  WRITE(*,*)  'Number of NaN elements:', count(bad)
     do II = 1, 6    
        if (bad2ND(II))then
            WRITE(*,*)   'NaN at index', II,   '  value =', real( GREEN_2ND(II )  )      
            
        end if
    
       END DO
 
  
  end if   
        
    END IF
    

  
  
 
 
    
     end subroutine CALCULATE_GF_INFINITE  
    
    subroutine CALCULATE_GF_INFINITE_FIELDSOURCE( THIS, SINGULARITY_FLAG, GREEN_1ST, GREEN_2ND )
    implicit none
    class( INFINITE_GREEN_GAUSS), intent( inout) ::  THIS
    integer, intent( in ) ::  SINGULARITY_FLAG
    COMPLEX*16, dimension(:), intent(OUT)  ::   GREEN_1ST
    COMPLEX*16, dimension(:), intent(OUT), optional ::     GREEN_2ND
     
   
   
     call THIS%CALCULATE_GF( SINGULARITY_FLAG, GREEN_1ST, GREEN_2ND )   !------------FIELD AND FILED--------!
   
        if( PRESENT( GREEN_2ND ) )then
            
            GREEN_2ND(1) = - GREEN_2ND(1)   !-----X*ETA-------------!
            GREEN_2ND(2) = - GREEN_2ND(2)   !-----X*THITA-------------!
            GREEN_2ND(3) =   GREEN_2ND(3)
            GREEN_2ND(4) = - GREEN_2ND(4)
            GREEN_2ND(5) =   GREEN_2ND(5) 
            GREEN_2ND(6) =   GREEN_2ND(6)  
        
        end if
  
    end subroutine CALCULATE_GF_INFINITE_FIELDSOURCE   
    
    
    
       subroutine CALCULATE_GF_INFINITE_SOURCESOURCE( THIS,SINGULARITY_FLAG, GREEN_1ST, GREEN_2ND )
    implicit none
    class( INFINITE_GREEN_GAUSS), intent( inout) ::  THIS
    integer, intent( in )::  SINGULARITY_FLAG
    COMPLEX*16, dimension(:), intent(OUT)  ::   GREEN_1ST
    COMPLEX*16, dimension(:), intent(OUT), optional ::     GREEN_2ND
     
   
   
     call THIS%CALCULATE_GF( SINGULARITY_FLAG, GREEN_1ST, GREEN_2ND )   !------------FIELD AND FILED--------!
   
   GREEN_1ST(2) = - GREEN_1ST(2)
   GREEN_1ST(3) = - GREEN_1ST(3)
 
  
  
       end subroutine CALCULATE_GF_INFINITE_SOURCESOURCE   
       
       
       
       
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
    
    
    !--- FIX: CMPLX without KIND returns SINGLE-precision complex; KIND = 8 keeps double ---!
    do JJ = 1, 3
        
    GREEN_1ST_HRV( JJ ) = CMPLX( GREEN_1STHR_VREAL( JJ ), GREEN_1STHV_IMAGE( JJ ), KIND = 8 )
    GREEN_2ND_HRV( JJ ) =  CMPLX( GREEN_2NDHRV_REAL( JJ ), GREEN_2NDHV_IMAGE( JJ ), KIND = 8 )
    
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
        
       GREEN_1ST_HRV( JJ ) = CMPLX( GREEN_1STHR_VREAL( JJ ), GREEN_1STHV_IMAGE( JJ ), KIND = 8 )
       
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
    GREEN_1STHV(3) =   K0_BAR*COMM_TERM*J0_VALUE    !--- FIX: sign (was -) ---!
    
    if(   PRESENT(GREEN_2NDHV)  )then
        
        !--- FIX: at h = 0, 1/h * J1(h) was Inf*0 = NaN. Use J1(x)/x -> 1/2 - x^2/16 ---!
        if ( DABS(K0_XBAR) > 1.0D-4 ) then
            K0_XBAR_INVERSE = 1.0D0/K0_XBAR
            GREEN_2NDHV( 1) = - K0BAR_SQUARE*COMM_TERM*( J0_VALUE - K0_XBAR_INVERSE*J1_VALUE )
        else
            GREEN_2NDHV( 1) = - K0BAR_SQUARE*COMM_TERM*( J0_VALUE - ( 0.5D0 - K0_XBAR*K0_XBAR/16.0D0 ) )
        end if
        GREEN_2NDHV( 2) = - K0BAR_SQUARE*COMM_TERM*J1_VALUE   !--- FIX: sign (was +) ---!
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
    THIS%VERTICAL_DISTANCE_V = - VERTICAL_DISTANCE  !---------------IMAGE POINTS-----------!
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
      real(8)   ::  XBAR_INVERSE, XBAR_NEW, DBAR, DBAR_INVERSE, DBAR_CUBE_INVERSE, K0BAR, PARA_ALPHA_EXP, PARA_ALPHA
      real(8)   ::  K0_BAR, K0_XBAR, PARA_ALPHA_INVERSE,SCALOR_FACTOR,T_INPUT, K_INPUT, KR_INPUT, &
                    Y0_VALUE, Y1_VALUE, FUNCTION_VALUE, K0_INPUT, E0_EXPOINTEGAL
      real(8)   ::  GREEN_INDEPENDENT(2), H_VECTOR(2), Y_VECTOR(2),GREEN(6)
      real(8)   ::  J_VECTOR(4)
      real(8)   ::  H0_VALUE, H1_VALUE



     
      H_VECTOR = 0.0D0
      Y_VECTOR = 0.0D0
      J_VECTOR = 0.0D0
      
         if(  DABS( XBAR ) <= H_SMALL )then   !--- FIX: was GLOBAL_TOLERANCE, which moved h = 0.001 off the grid ---!
         
         XBAR_INVERSE = 1.0D0 / H_SMALL
         XBAR_NEW = H_SMALL
     else
         
         XBAR_INVERSE = 1.0D0 / XBAR
         XBAR_NEW = XBAR
         
     end if
      
      DBAR = SQRT(XBAR_NEW*XBAR_NEW + YBAR*YBAR )
      
      DBAR_INVERSE = 1.0/DBAR
      DBAR_CUBE_INVERSE = DBAR_INVERSE*DBAR_INVERSE*DBAR_INVERSE
      
      K0_BAR = 1.0
      PARA_ALPHA_EXP = YBAR
      PARA_ALPHA = YBAR
      
      if( XBAR_NEW > PARA_ALPHA )then
          
          PARA_ALPHA = XBAR_NEW
          
      end if
    
      PARA_ALPHA_INVERSE= 1.0/PARA_ALPHA
      SCALOR_FACTOR = 2.0*PARA_ALPHA_INVERSE
      
   
      K0_XBAR = K0_BAR*XBAR_NEW
      DOF_INDEPENDENT = 2
      
      
  
      
    if(ABS(YBAR)<= 1.0E-6  )then
        
        !--- FIX: the old code filled GREEN(:), which is never used, and left
        !--- GREEN_INDEPENDENT uninitialised. It also dropped the Struve terms.
        !--- At v_tilde = 0 (I1 = I3 = 0), same as the Legendre routines:
        call THIS%SPECIAL_FUNCTION%BesselY0( XBAR_NEW, Y0_VALUE )
        call THIS%SPECIAL_FUNCTION%BesselY1( XBAR_NEW, Y1_VALUE )
        call THIS%SPECIAL_FUNCTION%StruveH0( XBAR_NEW, H0_VALUE )
        call THIS%SPECIAL_FUNCTION%StruveH1( XBAR_NEW, H1_VALUE )

        GREEN_INDEPENDENT(1) = - PROGRAM_CONSTANT%PI_CONSTANT*( H0_VALUE + Y0_VALUE )
        GREEN_INDEPENDENT(2) = - PROGRAM_CONSTANT%PI_CONSTANT*( 2.0D0/PROGRAM_CONSTANT%PI_CONSTANT &
                                                               - H1_VALUE - Y1_VALUE )

    else  !-----------------------------REGULAR CASE----------------------------!
        
        
       GREEN_INDEPENDENT = 0.0D0
     !-----------------------------LOCAL VARIBLES------------------------------!
            do II = 1, THIS%GAUSS_LAGUERRE%NUMBER_POINTS!-------------------------LOOP OF GAUSS POINTS-------------------!
                
                
                     
                     
                     T_INPUT = THIS%GAUSS_LAGUERRE%SEEDS_POINT( II )
                     K_INPUT = PARA_ALPHA_INVERSE*T_INPUT
                     
                     KR_INPUT = K_INPUT*XBAR_NEW
                     
               call       THIS%SPECIAL_FUNCTION%BesselJ0( KR_INPUT, J_VECTOR(1)  )
               call       THIS%SPECIAL_FUNCTION%BesselJ1( KR_INPUT, J_VECTOR(2)  )
               
                               
               call       THIS%SPECIAL_FUNCTION%BesselJ0( K0_XBAR, J_VECTOR(3)  )
               call       THIS%SPECIAL_FUNCTION%BesselJ1( K0_XBAR, J_VECTOR(4)  )     
               
        
                 do JJ = 1, DOF_INDEPENDENT      
       
                     	FUNCTION_VALUE =  FUNCTION_COMBINATION_INDEPENDENT(THIS, K_INPUT, K0_BAR, XBAR_NEW,YBAR, PARA_ALPHA, T_INPUT, J_VECTOR, JJ);  ! green----------//
				    	GREEN_INDEPENDENT( JJ )  = GREEN_INDEPENDENT( JJ ) + SCALOR_FACTOR * FUNCTION_VALUE *THIS%GAUSS_LAGUERRE%WEIGHTS_POINT( II );
                  
                 end do   
                 
                 
            end do  !-------------------------LOOP OF GAUSS POINTS-------------------!
    
            
            
            K0_INPUT = PARA_ALPHA_EXP *K0_BAR
            CALL THIS%SPECIAL_FUNCTION%EXPONENT_INTEGRAL_E0_MODIFY(K0_INPUT, E0_EXPOINTEGAL )
            

            
            do JJ = 1, DOF_INDEPENDENT
                
                 FUNCTION_VALUE = FUNCTION_COMBINATION_GLAPART2_INDEPENDENT(THIS, K0_BAR, XBAR_NEW, J_VECTOR, PARA_ALPHA, JJ );  ! green----------//
			     GREEN_INDEPENDENT( JJ ) = GREEN_INDEPENDENT( JJ )  - 2.0 * FUNCTION_VALUE * E0_EXPOINTEGAL;     
                 
            end do

            !--- GREEN_INDEPENDENT(2) holds 2 PV int e^{-k vt} J1(kh)/(k-1) dk here.
            !--- G_h = d/dh [ 2 PV int e^{-k vt} J0/(k-1) dk ]
            !---     = -(2/h)(1 - vt/d) - 2 PV int e^{-k vt} J1/(k-1) dk
            !--- FIX: first term was +, and it now applies to the regular case only
            GREEN_INDEPENDENT(2) = - 2.0D0*( 1.0D0 - YBAR*DBAR_INVERSE)*XBAR_INVERSE - GREEN_INDEPENDENT(2)

    end  if
    
    
    
     
     GREEN1STHV = 0.0D0

     GREEN1STHV( 1 ) =   GREEN_INDEPENDENT(1)
	 GREEN1STHV( 2 ) =   GREEN_INDEPENDENT( 2 )
     GREEN1STHV( 3 ) =   2.0D0 / DBAR + GREEN1STHV( 1 )        !--- FIX: +2/d (was -2/d) ---!

     if( PRESENT(GREEN2NDHV)  )then


     		!-----------------second order derivatives--------------------------//
            !--- FIX: signs of the explicit 1/d, 1/d^3 terms (Gauss-module convention) ---!

        GREEN2NDHV( 1 ) = - 2.0D0*YBAR*DBAR_CUBE_INVERSE - 2.0D0*DBAR_INVERSE -  GREEN1STHV(1) - GREEN1STHV(2)*XBAR_INVERSE  !----hh---!
        GREEN2NDHV( 2 ) = - 2.0D0*XBAR_NEW*DBAR_CUBE_INVERSE + GREEN1STHV(2)                                                !----hv---!
		GREEN2NDHV( 3 ) =   2.0D0*YBAR*DBAR_CUBE_INVERSE + 2.0D0*DBAR_INVERSE +  GREEN1STHV( 1 )                            !----vv---!
		

 
        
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
     real(8)  ::  XBAR_INVERSE, X_BAR_NEW, DBAR, DBAR_INVERSE, DBAR_CUBE_INVERSE
     real(8) :: A_VALUE, B_VALUE, Y0_VALUE, Y1_VALUE, H0_VALUE, H1_VALUE,   COMM_TERM, PI_CONSTANT, TWO_OVERPI,I1_INTEGRAL,I3_INTEGRAL
     real(8)   ::  GREEN_INDEPENDENT(2)
     
    
     
     if(  DABS( XBAR ) <= H_SMALL  )then   !--- FIX: was GLOBAL_TOLERANCE, which moved h = 0.001 off the grid ---!
        
           X_BAR_NEW = H_SMALL
         XBAR_INVERSE = 1.0D0 / H_SMALL
       
     else
          X_BAR_NEW = XBAR
         XBAR_INVERSE = 1.0D0 / XBAR
              
     end if
     
     
     
     A_VALUE = 0.0D0
     B_VALUE = YBAR
     
     DBAR = DSQRT( X_BAR_NEW*X_BAR_NEW + YBAR*YBAR )
     DBAR_INVERSE = 1.0D0/DBAR
     DBAR_CUBE_INVERSE = DBAR_INVERSE*DBAR_INVERSE*DBAR_INVERSE
     
     
    
   CALL  THIS%SPECIAL_FUNCTION%BesselY0(X_BAR_NEW, Y0_VALUE);
   CALL  THIS%SPECIAL_FUNCTION%BesselY1(X_BAR_NEW, Y1_VALUE);
      
   CALL  THIS%SPECIAL_FUNCTION%StruveH0(X_BAR_NEW, H0_VALUE );
   CALL  THIS%SPECIAL_FUNCTION%StruveH1(X_BAR_NEW, H1_VALUE );
   

   COMM_TERM = EXP( -YBAR )
   PI_CONSTANT = PROGRAM_CONSTANT%PI_CONSTANT
   
 
            
    TWO_OVERPI = 2.0D0 / PI_CONSTANT
            
      
    I1_INTEGRAL = 0.0D0
    I3_INTEGRAL = 0.0D0
    
    
    if( DABS(YBAR) > 1.0E-6 )THEN
        
      I1_INTEGRAL =  GAUSSLEGENDRE_INTEGRATION( THIS, A_VALUE, B_VALUE, X_BAR_NEW, YBAR, 1 )
      I3_INTEGRAL =  GAUSSLEGENDRE_INTEGRATION( THIS, A_VALUE, B_VALUE, X_BAR_NEW, YBAR, 2 )
       
    end if
    
    
    
    
    
    GREEN_INDEPENDENT( 1 )  = -  PI_CONSTANT * COMM_TERM * ( H0_VALUE + Y0_VALUE ) - I1_INTEGRAL                       !----------------- F(X,Y)-----------------//
    GREEN_INDEPENDENT( 2 )  = -  PI_CONSTANT * COMM_TERM * (TWO_OVERPI - H1_VALUE - Y1_VALUE ) + X_BAR_NEW * I3_INTEGRAL!--------------- DF(X,Y)/DX----------------//
     
    
    
     GREEN1STHV( 1 ) =   GREEN_INDEPENDENT(1)
	 GREEN1STHV( 2 ) =   GREEN_INDEPENDENT( 2 )
     GREEN1STHV( 3 ) =  2.0D0 / DBAR + GREEN1STHV( 1 )        !--- FIX: +2/d (was -2/d) ---!

     if( PRESENT(GREEN2NDHV)  )then


     		!-----------------second order derivatives--------------------------//

        GREEN2NDHV( 1 ) = - 2.0D0*YBAR*DBAR_CUBE_INVERSE - 2.0D0*DBAR_INVERSE -  GREEN1STHV(1) - GREEN1STHV(2)*XBAR_INVERSE   !----hh---!
        GREEN2NDHV( 2 ) = - 2.0D0*X_BAR_NEW*DBAR_CUBE_INVERSE + GREEN1STHV(2)   !--- FIX: -2h/d^3, extra -4/h(1-v/d) term removed ---!
		GREEN2NDHV( 3 ) =   2.0D0*YBAR*DBAR_CUBE_INVERSE + 2.0D0*DBAR_INVERSE +  GREEN1STHV( 1 )                             !----vv---!
		

 
     end if
        
 

    
     
     end subroutine CALCUALTE_GAUSSLEGENDRE_HVFIXORDER 
     
   subroutine CALCUALTE_GAUSSLEGENDRE_HVADAPTIVE(THIS, XBAR, YBAR, GREEN1STHV, GREEN2NDHV )
    implicit none
     class(INFINITE_GREEN_GAUSS), intent( in) :: THIS
     real(8), intent( in )::  XBAR, YBAR
     REAL(8), DIMENSION(3),intent( out )   ::  GREEN1STHV
     REAL(8), DIMENSION(3), intent( out ) , optional::  GREEN2NDHV
     
     !-----------------------------LOCAL VARAIBLES-------------------------!
     real(8)  ::  XBAR_INVERSE, X_BAR_NEW, DBAR, DBAR_INVERSE, DBAR_CUBE_INVERSE
     real(8) :: A_VALUE, B_VALUE, Y0_VALUE, Y1_VALUE, H0_VALUE, H1_VALUE,   COMM_TERM, PI_CONSTANT, TWO_OVERPI,I1_INTEGRAL,I3_INTEGRAL,TOLERANCE_INPUT
     real(8)   ::  GREEN_INDEPENDENT(2)
     
     
     if(  DABS( XBAR ) <= H_SMALL  )then   !--- FIX: was GLOBAL_TOLERANCE, which moved h = 0.001 off the grid ---!
        
         
         XBAR_INVERSE = 1.0D0 / H_SMALL
           X_BAR_NEW = H_SMALL
     else
         
         XBAR_INVERSE = 1.0D0 / XBAR
               X_BAR_NEW = XBAR
     end if
     
     
     
     A_VALUE = 0.0D0
     B_VALUE = YBAR
     
     DBAR = DSQRT( X_BAR_NEW*X_BAR_NEW + YBAR*YBAR )
     DBAR_INVERSE = 1.0D0/DBAR
     DBAR_CUBE_INVERSE = DBAR_INVERSE*DBAR_INVERSE*DBAR_INVERSE
     
     
    
   CALL  THIS%SPECIAL_FUNCTION%BesselY0(X_BAR_NEW, Y0_VALUE);
   CALL  THIS%SPECIAL_FUNCTION%BesselY1(X_BAR_NEW, Y1_VALUE);
      
   CALL  THIS%SPECIAL_FUNCTION%StruveH0(X_BAR_NEW, H0_VALUE );
   CALL  THIS%SPECIAL_FUNCTION%StruveH1(X_BAR_NEW, H1_VALUE );
   

   COMM_TERM = EXP( -YBAR )
   PI_CONSTANT = PROGRAM_CONSTANT%PI_CONSTANT
   
 
            
    TWO_OVERPI = 2.0D0 / PI_CONSTANT
            
      
    I1_INTEGRAL = 0.0D0
    I3_INTEGRAL = 0.0D0
    
    !--- FIX: use the tolerance stored in the object when it has been set ---!
    if ( THIS%TOLERANCE > 0.0D0 ) then
        TOLERANCE_INPUT = THIS%TOLERANCE
    else
        TOLERANCE_INPUT = PROGRAM_CONSTANT%GLOBAL_TOLERANCE
    end if

    if( DABS(YBAR) > 1.0E-6 )THEN
        
      !--- FIX (false convergence): for v_tilde >> h the integrands of I1, I3 have a peak
      !--- of width ~h at t = 0 that the coarse 4-node estimates miss, so the adaptive
      !--- loop stopped early (e.g. h = 0.001, v = 20.6: I3 = 2.7e-4 instead of 2.6e-3).
      !--- Substitute t = h*sinh(s), s in [0, asinh(v_tilde/h)]:
      !---   I1 =        int 2 e^{h sinh s - v} ds
      !---   I3 = 1/h^2  int 2 e^{h sinh s - v} / cosh^2 s ds
      !--- Tolerances are set so the error in G and in all derivatives is about TOL.
      B_VALUE = ASINH( YBAR / X_BAR_NEW )
      I1_INTEGRAL =  ADAPTIVE_GAUSSLEGENDRE_INTEGRATION( THIS, A_VALUE, B_VALUE, X_BAR_NEW, YBAR, 3, TOLERANCE_INPUT )
      !--- I3 tolerance TOL*h^2: G_hh contains G_h/h = ... + I3, so the error in I3 itself must be ~TOL
      I3_INTEGRAL =  ADAPTIVE_GAUSSLEGENDRE_INTEGRATION( THIS, A_VALUE, B_VALUE, X_BAR_NEW, YBAR, 4, &
                                                         TOLERANCE_INPUT*X_BAR_NEW*X_BAR_NEW ) / ( X_BAR_NEW*X_BAR_NEW )
       
    end if
    
    
    
    
    
    GREEN_INDEPENDENT( 1 )  = -  PI_CONSTANT * COMM_TERM * ( H0_VALUE + Y0_VALUE ) - I1_INTEGRAL                       !----------------- F(X,Y)-----------------//
    GREEN_INDEPENDENT( 2 )  = -  PI_CONSTANT * COMM_TERM * (TWO_OVERPI - H1_VALUE - Y1_VALUE ) + X_BAR_NEW * I3_INTEGRAL!--------------- DF(X,Y)/DX----------------//
     
    
    
     GREEN1STHV( 1 ) =   GREEN_INDEPENDENT(1)
	 GREEN1STHV( 2 ) =   GREEN_INDEPENDENT( 2 )
     GREEN1STHV( 3 ) =  2.0D0 / DBAR + GREEN1STHV( 1 )        !--- FIX: +2/d (was -2/d) ---!

     if( PRESENT(GREEN2NDHV)  )then


     		!-----------------second order derivatives--------------------------//
            !--- FIX: signs of the explicit 1/d, 1/d^3 terms (Gauss-module convention) ---!

        GREEN2NDHV( 1 ) = - 2.0D0*YBAR*DBAR_CUBE_INVERSE - 2.0D0*DBAR_INVERSE -  GREEN1STHV(1) - GREEN1STHV(2)*XBAR_INVERSE   !----hh---!
        GREEN2NDHV( 2 ) = - 2.0D0*X_BAR_NEW*DBAR_CUBE_INVERSE + GREEN1STHV(2)                                                 !----hv---!
		GREEN2NDHV( 3 ) =   2.0D0*YBAR*DBAR_CUBE_INVERSE + 2.0D0*DBAR_INVERSE +  GREEN1STHV( 1 )                             !----vv---!
		

 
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

         case(3)   !--- I1 integrand in s, t = h sinh(s) ---!

               TEMP_VALUE = 2.0D0*DEXP( XBAR*SINH(K_INPUT) - YBAR )

         case(4)   !--- h^2 * I3 integrand in s, t = h sinh(s) ---!

               TEMP_VALUE = 2.0D0*DEXP( XBAR*SINH(K_INPUT) - YBAR ) / ( COSH(K_INPUT)**2 )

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