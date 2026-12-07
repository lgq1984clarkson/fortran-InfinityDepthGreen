module INFINITE_DEPTH_GREEN_MODULE
    
    use BASIC_GREENFUNCTION_MODULE
    use polynominal_module
    use special_function_module
    USE MODEL_CONSTANT_PARAMTERS
    
  implicit none
  
 
    
    type, EXTENDS(  BASIC_GREEN_FREESURFACE  )   :: INFINITE_GREEN_GLOBAL
        
        class( INFINITE_PLOY),        allocatable ::   GLOBAL_POLYNOMINAL_FUNCTION
        class(SPECIAL_FUNCITON_TYPE), allocatable ::   SPECIAL_FUNCTION
        
        
        real(8)   ::  PARAMETER_ROU
        real(8)   ::  PARAMETER_ALPHA
        real(8)   ::  PARAMETER_BETA
        real(8)   ::  PARAMTER_GAMA = 0.5772156649D0
        
        real(8)   ::   WAVE_NUMBER

        COMPLEX*16    ::  L_PARAMETER, LH_PARAMETER , LV_PARAMETER
        COMPLEX*16    ::  W_PARAMETER, WH_PARAMETER , WV_PARAMETER
        
    contains
    
    procedure  ::   ALLOCATE_REQUIRED_FUNCTION
    procedure  ::   UPDATE_FILED_SOURCE_INFORMATION  =>  UPDATE_INFORMAITON_INFINITE
    procedure  ::   CALCULATE_GF  =>  CALCULATE_GF_INFINITE   !-------------FEILD AND FIELD---------!
    procedure  ::   CALCULATE_GF_FIELDSOURCE  =>  CALCULATE_GF_INFINITE_FIELDSOURCE  !-------FIELD AND SOURCE----------!
    procedure  ::   CALCULATE_GF_SOURCE  =>  CALCULATE_GF_INFINITE_SOURCESOURCE !-------SOURCE AND SOURCE----------!
    
    procedure  ::   CALCULATE_GF_HORIZONTAL  =>   CALCULATE_GF_HORIZONTALINFINITENONDIMENSION
    procedure  ::   CALCULATE_GF_HORIZONTAL_SEPERATE => CALCULATE_GF_HORIZONTALINFINITENONDIMENSION_SEPERATE
!    procedure  ::   CALCULATE_GF_HORIZONTAL_SEPERATEREAL => CALCULATE_GF_HORIZONTALINFINITENONDIMENSION_SEPERATEREAL
    
    procedure  ::  PLOT_DIAGRAM
    procedure  ::  PLOT_DIAGRAM2
    procedure  ::  CALCULATE_GF_INFINITE_NONDIMENSION
    procedure  ::  UPDATE_INFORMAITON_INFINITE_TYPE2
    
    end type INFINITE_GREEN_GLOBAL
    
    
    
    contains
    
    subroutine ALLOCATE_REQUIRED_FUNCTION( THIS )
    implicit none
    class( INFINITE_GREEN_GLOBAL), intent( inout) ::  THIS
    
    integer ::  ALLOCATE_ARRAY_FLAG
    
    allocate( THIS%GLOBAL_POLYNOMINAL_FUNCTION, &
              THIS%SPECIAL_FUNCTION, &
              STAT = ALLOCATE_ARRAY_FLAG  )
    
    IF( ALLOCATE_ARRAY_FLAG /= 0  )THEN
        
        WRITE(*,*) 'ERROR IN ALLOCATING THE BODY GREEN FUNCTION'
        PAUSE
        
    END IF
    
    
    
    CALL  THIS%GLOBAL_POLYNOMINAL_FUNCTION%INITILIZE_PARAMETER
    
    
    end subroutine ALLOCATE_REQUIRED_FUNCTION
    
    
    
    
    !------------------------------DIMENSION VALUE-------------------------------------------!
    !-----------------------------------------------HORIZONTAL DISTANCE(2D)--------------------------!
    !-----------------------------------------------VERTICAL DISTANCE(1D)--------------------------!
    !------------------------------------R^2 + V^2 (3D)-----------------------------------!
    subroutine UPDATE_INFORMAITON_INFINITE_TYPE2(THIS,   HORIZONTAL_R, VERTICAL_DISTANCE,   IMAGE_DISTANCE_IMAGE )
    class( INFINITE_GREEN_GLOBAL), intent( inout) ::  THIS
    
   ! real(8), dimension(:), intent(in)   ::    WAVE_NUMBER
    real(8),   intent(in)   ::    HORIZONTAL_R   !--------------------R-------------!
    real(8),   intent(in)   ::    VERTICAL_DISTANCE   !---------------Z+ZITA------------!
     real(8),   intent(in)   ::     IMAGE_DISTANCE_IMAGE
   !----------------------LOCAL VARIABLES-------------------!
    
    integer  ::   METHOD_OPTION
 
    real(8) , dimension(4) ::  PARAMETER_L
    real(8) , dimension(4) ::  PARAMETER_LH
    real(8)   ::  DMINUS_V, DMINUS_V_TEMP,ALPHA_TEMP,VALUE_TEMP1
    
    real(8)   ::  P_TEMP,R_TEMP,P_START_TEMP,Q_START_TEMP,R_START_TEMP
    real(8)   ::  ROU_TEMP, ROU_TEMP2,ROU_TEMP3, DENOMINATOR_TEMP,BETA_TEMP,DISTANCE_CUBE_TEMP
    real(8)  ::  MAGNITUDE_TEMP, H0_VALUE, H1_VALUE,TEMP_VALUE
    real(8)  ::  J0_VALUE, J1_VALUE,ONEVOERD_TEMP,DISTANCE_CUBE_TEMP2
    real(8)  ::   L_PARAMETER_TEMP, LV_PARAMETER_TEMP, LH_PARAMETER_TEMP
    real(8)  :: RADIUS_DISTANCE_IMAGE_COPY
    

  !-----------------------THIS PARAMTER---------------------------------
    THIS%PARAMETER_ROU = IMAGE_DISTANCE_IMAGE/(1.0D0 + IMAGE_DISTANCE_IMAGE )
    
    RADIUS_DISTANCE_IMAGE_COPY =   IMAGE_DISTANCE_IMAGE 
    
     if( DABS( IMAGE_DISTANCE_IMAGE  ) <= PROGRAM_CONSTANT%GLOBAL_TOLERANCE  )then
         
         RADIUS_DISTANCE_IMAGE_COPY = PROGRAM_CONSTANT%GLOBAL_TOLERANCE
         
     end if
     
     
     ONEVOERD_TEMP = 1.0D0/RADIUS_DISTANCE_IMAGE_COPY
     
    THIS%PARAMETER_BETA = HORIZONTAL_R*ONEVOERD_TEMP
    THIS%PARAMETER_ALPHA = - VERTICAL_DISTANCE*ONEVOERD_TEMP
    
  
    DMINUS_V =  RADIUS_DISTANCE_IMAGE_COPY - VERTICAL_DISTANCE

    DMINUS_V_TEMP = 1.0D0/DMINUS_V
    
    ALPHA_TEMP = 1.0D0 - THIS%PARAMETER_ALPHA
    VALUE_TEMP1 = 0.50D0*DMINUS_V
  
    P_TEMP = DEXP( VERTICAL_DISTANCE )*( DLOG(VALUE_TEMP1) + THIS%PARAMTER_GAMA - 2.0D0*RADIUS_DISTANCE_IMAGE_COPY*RADIUS_DISTANCE_IMAGE_COPY ) + &
                RADIUS_DISTANCE_IMAGE_COPY*RADIUS_DISTANCE_IMAGE_COPY - VERTICAL_DISTANCE
    
     call THIS%GLOBAL_POLYNOMINAL_FUNCTION%CALCUALTE_FUNCTION( THIS%PARAMETER_ROU, PARAMETER_L, PARAMETER_LH)
   
     
     
     
     
     ROU_TEMP = 1.0D0 - THIS%PARAMETER_ROU
     ROU_TEMP2 = ( 1.0D0 - 2.0D0*THIS%PARAMETER_ROU)*THIS%PARAMETER_ROU

 !----------------------------------------L FUNCTION-------------------------------------!    
 !----------------------------------------L FUNCTION-------------------------------------!    
     
     
     DENOMINATOR_TEMP = 1.0D0 + 6.0D0*THIS%PARAMETER_ALPHA*THIS%PARAMETER_ROU*ROU_TEMP
     
     if( DABS( DENOMINATOR_TEMP ) <= PROGRAM_CONSTANT%GLOBAL_TOLERANCE)then
        DENOMINATOR_TEMP =  PROGRAM_CONSTANT%GLOBAL_TOLERANCE
     end if
     
     DENOMINATOR_TEMP = 1.0D0/DENOMINATOR_TEMP
     
     BETA_TEMP = 1.0D0 - THIS%PARAMETER_BETA
     
     
    R_TEMP = BETA_TEMP*PARAMETER_L( 1 ) - THIS%PARAMETER_BETA*PARAMETER_L( 2 ) - &
             THIS%PARAMETER_ALPHA*PARAMETER_L( 3 )*DENOMINATOR_TEMP  + &
             THIS%PARAMETER_BETA*BETA_TEMP*PARAMETER_L( 4 )
    
    
    DISTANCE_CUBE_TEMP = 1.0D0 + RADIUS_DISTANCE_IMAGE_COPY*RADIUS_DISTANCE_IMAGE_COPY*RADIUS_DISTANCE_IMAGE_COPY
    DISTANCE_CUBE_TEMP = 1.0D0/DISTANCE_CUBE_TEMP
 
    ROU_TEMP3 = ROU_TEMP*ROU_TEMP*ROU_TEMP
    
    
!   L_PARAMETER_TEMP = - ONEVOERD_TEMP + 2.0D0*P_TEMP*DISTANCE_CUBE_TEMP + 2.0D0*THIS%PARAMETER_ROU*ROU_TEMP3*R_TEMP 
    L_PARAMETER_TEMP =  2.0D0*P_TEMP*DISTANCE_CUBE_TEMP + 2.0D0*THIS%PARAMETER_ROU*ROU_TEMP3*R_TEMP 

   LV_PARAMETER_TEMP  =     L_PARAMETER_TEMP   -  2.0D0*ONEVOERD_TEMP
   
  THIS%L_PARAMETER   = CMPLX(L_PARAMETER_TEMP,  0.0D0 )  
  THIS%LV_PARAMETER  = CMPLX(LV_PARAMETER_TEMP, 0.0D0 )
  
 
   !----------------------------------------L FUNCTION-------------------------------------!    
   !----------------------------------------L FUNCTION-------------------------------------!    

    
    P_START_TEMP = ( THIS%PARAMETER_BETA  + HORIZONTAL_R )*DMINUS_V_TEMP - 2.0D0*THIS%PARAMETER_BETA   + &
                    2.0D0*RADIUS_DISTANCE_IMAGE_COPY*DEXP( VERTICAL_DISTANCE ) - HORIZONTAL_R
    
    Q_START_TEMP = DEXP( - RADIUS_DISTANCE_IMAGE_COPY )*BETA_TEMP*( 1.0D0 + RADIUS_DISTANCE_IMAGE_COPY*DISTANCE_CUBE_TEMP )
    
    R_START_TEMP = THIS%PARAMETER_BETA*PARAMETER_LH(1) - ALPHA_TEMP*PARAMETER_LH(2) + &
                   THIS%PARAMETER_BETA*BETA_TEMP*ROU_TEMP2*PARAMETER_LH(3)
  
   LH_PARAMETER_TEMP  = 2.0D0*P_START_TEMP*DISTANCE_CUBE_TEMP - 4.0D0*Q_START_TEMP +&
                      2.0D0*THIS%PARAMETER_ROU*ROU_TEMP3*R_START_TEMP
    
   THIS%LH_PARAMETER = CMPLX( LH_PARAMETER_TEMP, 0.0D0 )
    
 !--------------------------------DONE FOR THE LOCAL PARTS----------------------------!
   
   
   !----------------------START WITH THE W PARTS--------------------------------!
   !----------------------START WITH THE W PARTS--------------------------------!
    
    
    MAGNITUDE_TEMP = PROGRAM_CONSTANT%M2PI_CONSTANT*DEXP( VERTICAL_DISTANCE )
    TEMP_VALUE = PROGRAM_CONSTANT%M2PI_CONSTANT
    
    
    call THIS%SPECIAL_FUNCTION%StruveH0( HORIZONTAL_R, H0_VALUE )   
    call THIS%SPECIAL_FUNCTION%StruveH1( HORIZONTAL_R, H1_VALUE )
    
    
    call THIS%SPECIAL_FUNCTION%BesselJ0( HORIZONTAL_R, J0_VALUE )
    call THIS%SPECIAL_FUNCTION%BesselJ1( HORIZONTAL_R, J1_VALUE )
     
    H1_VALUE = 2.0D0*PROGRAM_CONSTANT%ONEOVER_PI_CONSTANT - H1_VALUE
    
    
    THIS%W_PARAMETER =  CMPLX( MAGNITUDE_TEMP*H0_VALUE, -MAGNITUDE_TEMP*J0_VALUE )
    THIS%WH_PARAMETER = CMPLX( MAGNITUDE_TEMP*H1_VALUE,  MAGNITUDE_TEMP*J1_VALUE )
    
    THIS%WV_PARAMETER = THIS%W_PARAMETER
    
   !----------------------DONE WITH THE W PARTS--------------------------------!
   !----------------------DONE WITH THE W PARTS--------------------------------!     
    
    
    end subroutine UPDATE_INFORMAITON_INFINITE_TYPE2
    
    
    subroutine UPDATE_INFORMAITON_INFINITE(THIS,WAVE_NUMBER,  POSITION_FIELD, POSITION_SOURCE )
    implicit none
    class( INFINITE_GREEN_GLOBAL), intent( inout) ::  THIS
    
    real(8), dimension(:), intent(in)   ::    WAVE_NUMBER
    real(8), dimension(:), intent(in)   ::    POSITION_FIELD
    real(8), dimension(:), intent(in)   ::    POSITION_SOURCE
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
  
  !------------------------NON-DIMENSIONLIZED BY THE T
    call THIS%UPDATE_INFORMAITON_INFINITE_TYPE2(   THIS%HORIZONTAL_DISTANCE_R, THIS%VERTICAL_DISTANCE_V, THIS%DISTANCE_IMAGE_POINT )  !-------------------------CALCULATE NONDIMENSION VARIABLES-----------------!
    
    
    
    
    if( DABS(THIS%HORIZONTAL_DISTANCE_R) > PROGRAM_CONSTANT%GLOBAL_TOLERANCE )then
        
     THIS%X_DIRECTION = DX/HORIZONTAL_R
     
     THIS%Y_DIRECTION = DY/HORIZONTAL_R
     
    else
        
        THIS%X_DIRECTION = 0.0D0
        THIS%Y_DIRECTION = 0.0D0
        
    end if
    
  
    end subroutine UPDATE_INFORMAITON_INFINITE
    
    
!     subroutine CALCULATE_GF_INFINITE( THIS, GREEN_1ST, GREEN_2ND )
!    implicit none
!    class( INFINITE_GREEN_GLOBAL), intent( inout) ::  THIS
!    COMPLEX*16, dimension(:), intent(OUT)  ::   GREEN_1ST
!    COMPLEX*16, dimension(:), intent(OUT), optional ::     GREEN_2ND
!     
!     
!     
!   !--------------------------LOCAL VARIABLES-----------------------!
!    integer       ::   METHOD_OPTION
!    real(8)       ::   ONEVOERD_TEMP,ONEVOERD_CUBE_TEMP,ONEOVERH_TEMP, SCALE, SCALE_SQUARE 
!    real(8)       ::   SCALE_CUBE,HORIZONTAL_TEMP
!    complex*16    ::   GFREESURFACE_WAVE,GFREESURFACE_WAVE_H,GFREESURFACE_WAVE_V
! 
!     complex*16  ::   GFREESURFACE_WAVE_HH, GFREESURFACE_WAVE_HV,GFREESURFACE_WAVE_VV, &
!                      GFREESURFACE_WAVE_XX, GFREESURFACE_WAVE_XY, GFREESURFACE_WAVE_XZ, &
!                      GFREESURFACE_WAVE_YY, GFREESURFACE_WAVE_YZ, GFREESURFACE_WAVE_ZZ
! 
!   
!    GREEN_1ST(:) = CMPLX(0.0D0, 0.0D0)
!    
!    
!    GFREESURFACE_WAVE   = THIS%L_PARAMETER + THIS%W_PARAMETER   
!    
!    GFREESURFACE_WAVE_H = THIS%LH_PARAMETER + THIS%WH_PARAMETER
!    
!    
!    GFREESURFACE_WAVE_V = CMPLX( 0.0D0, 0.0D0 )
!    
!    ONEVOERD_TEMP = 1.0D0/THIS%DISTANCE_IMAGE_POINT
!    ONEOVERH_TEMP = 1.0D0/THIS%HORIZONTAL_DISTANCE_R
!    
!    
!    ONEVOERD_CUBE_TEMP = ONEVOERD_TEMP*ONEVOERD_TEMP*ONEVOERD_TEMP
! 
!    
!    METHOD_OPTION = 2
!    select case(METHOD_OPTION)
! 
!    case(1)
!   
!      GFREESURFACE_WAVE_V = GFREESURFACE_WAVE - 2.0D0*ONEVOERD_TEMP  
!      
!     case default
! 
!       GFREESURFACE_WAVE_V = THIS%LV_PARAMETER + THIS%WV_PARAMETER
! 
!    end select
!    
!    SCALE        = THIS%WAVE_NUMBER  
!    SCALE_SQUARE = THIS%WAVE_NUMBER*THIS%WAVE_NUMBER
!    
!    
!    
!    GREEN_1ST(1) = -  SCALE*GFREESURFACE_WAVE    !-----------------GREEEN FUNCTION ITSELFT--------!
!    
!    GREEN_1ST(2) = -  SCALE_SQUARE*THIS%X_DIRECTION*GFREESURFACE_WAVE_H  !-------GRADIENT OF GREEN FUNCTION--X DIRECTION---!
!    GREEN_1ST(3) = -  SCALE_SQUARE*THIS%Y_DIRECTION*GFREESURFACE_WAVE_H  !-------GRADIENT OF GREEN FUNCTION--Y DIRECTION---!
!    GREEN_1ST(4) = -  SCALE_SQUARE*GFREESURFACE_WAVE_V                 !-------GRADIENT OF GREEN FUNCTION--Z DIRECTION---!
!    
! 
! 
!    if ( PRESENT(GREEN_2ND) )then
!        
!        GREEN_2ND(:) = CMPLX( 0.0D0, 0.0D0 )
!        
!       if( DABS(THIS%HORIZONTAL_DISTANCE_R) > PROGRAM_CONSTANT%GLOBAL_TOLERANCE )then
!           
!           
!          !------------------------------Second-order derivatives of the GHH, GHV, GVV--------------------!       
!        SCALE_CUBE = SCALE*SCALE_SQUARE       
!        HORIZONTAL_TEMP = 1.0D0/THIS%HORIZONTAL_DISTANCE_R
!        
!        GFREESURFACE_WAVE_HH = - 2.0D0*THIS%VERTICAL_DISTANCE_V*ONEVOERD_CUBE_TEMP + &
!                                 2.0D0*ONEVOERD_TEMP -  &
!                                 GFREESURFACE_WAVE - HORIZONTAL_TEMP*GFREESURFACE_WAVE_H
!        
!        GFREESURFACE_WAVE_HV = 2.0D0*THIS%HORIZONTAL_DISTANCE_R*ONEVOERD_CUBE_TEMP + GFREESURFACE_WAVE_H
!        
!        GFREESURFACE_WAVE_VV = 2.0D0*THIS%VERTICAL_DISTANCE_V*ONEVOERD_CUBE_TEMP - &
!                               2.0D0*ONEVOERD_TEMP + GFREESURFACE_WAVE_H 
!        
!        
!        GFREESURFACE_WAVE_XX =  THIS%X_DIRECTION*THIS%X_DIRECTION*GFREESURFACE_WAVE_HH + THIS%Y_DIRECTION*THIS%Y_DIRECTION*ONEOVERH_TEMP*GFREESURFACE_WAVE_H
!        GFREESURFACE_WAVE_XY =  THIS%X_DIRECTION*THIS%Y_DIRECTION*( GFREESURFACE_WAVE_HH  - ONEOVERH_TEMP*GFREESURFACE_WAVE_H )
!        GFREESURFACE_WAVE_XZ =  THIS%X_DIRECTION*GFREESURFACE_WAVE_HV
!
!       GFREESURFACE_WAVE_YY =  THIS%Y_DIRECTION*THIS%Y_DIRECTION*GFREESURFACE_WAVE_HH + THIS%X_DIRECTION*THIS%X_DIRECTION*ONEOVERH_TEMP*GFREESURFACE_WAVE_H
!       GFREESURFACE_WAVE_YZ =  THIS%Y_DIRECTION*GFREESURFACE_WAVE_HV
!       
!       GFREESURFACE_WAVE_ZZ = GFREESURFACE_WAVE_VV
!       
!        
!        GREEN_2ND(1) = - SCALE_CUBE*GFREESURFACE_WAVE_XX
!        GREEN_2ND(2) = - SCALE_CUBE*GFREESURFACE_WAVE_XY
!        GREEN_2ND(3) = - SCALE_CUBE*GFREESURFACE_WAVE_XZ
!        GREEN_2ND(4) = - SCALE_CUBE*GFREESURFACE_WAVE_YY
!        GREEN_2ND(5) = - SCALE_CUBE*GFREESURFACE_WAVE_YZ
!        GREEN_2ND(6) = - SCALE_CUBE*GFREESURFACE_WAVE_ZZ    
! 
!       
!        ELSE
!       
!         !------------------------------Second-order derivatives of the GHH, GHV, GVV--------------------!       
!        SCALE_CUBE = SCALE*SCALE_SQUARE       
!   
!        
!        GFREESURFACE_WAVE_VV = 2.0D0*THIS%VERTICAL_DISTANCE_V*ONEVOERD_CUBE_TEMP - &
!                               2.0D0*ONEVOERD_TEMP + GFREESURFACE_WAVE_H 
!        
!        
!        GFREESURFACE_WAVE_XX  =  CMPLX( 0.0D0, 0.0D0 )
!        GFREESURFACE_WAVE_XY  =  CMPLX( 0.0D0, 0.0D0 )
!        GFREESURFACE_WAVE_XZ  =  CMPLX( 0.0D0, 0.0D0 )
!       GFREESURFACE_WAVE_YY   =  CMPLX( 0.0D0, 0.0D0 )
!       GFREESURFACE_WAVE_YZ   =  CMPLX( 0.0D0, 0.0D0 )
!       
!       GFREESURFACE_WAVE_ZZ = GFREESURFACE_WAVE_VV
!       
!        
!        GREEN_2ND(1) = - SCALE_CUBE*GFREESURFACE_WAVE_XX
!        GREEN_2ND(2) = - SCALE_CUBE*GFREESURFACE_WAVE_XY
!        GREEN_2ND(3) = - SCALE_CUBE*GFREESURFACE_WAVE_XZ
!        GREEN_2ND(4) = - SCALE_CUBE*GFREESURFACE_WAVE_YY
!        GREEN_2ND(5) = - SCALE_CUBE*GFREESURFACE_WAVE_YZ
!        GREEN_2ND(6) = - SCALE_CUBE*GFREESURFACE_WAVE_ZZ    
!       
!        end if
!        
!        
!       END IF
!    
!    
!    
!     end subroutine CALCULATE_GF_INFINITE
     
     subroutine CALCULATE_GF_INFINITE( THIS, SINGULARITY_FLAG, GREEN_1ST, GREEN_2ND )     !-------------------------DIMENSION VALUE----------------------!
    implicit none
    class( INFINITE_GREEN_GLOBAL), intent( inout) ::  THIS
    integer, intent( in ) ::  SINGULARITY_FLAG
    COMPLEX*16, dimension(:), intent(OUT)  ::   GREEN_1ST
    COMPLEX*16, dimension(:), intent(OUT), optional ::     GREEN_2ND
     
     
     
   !--------------------------LOCAL VARIABLES-----------------------!
    integer       ::   METHOD_OPTION
    real(8)       ::   ONEVOERD_TEMP,ONEVOERD_CUBE_TEMP,ONEOVERH_TEMP 
    real(8)       ::   SCALE, SCALE_SQUARE, SCALE_CUBE 
    complex*16    ::   GFREESURFACE_WAVE,GFREESURFACE_WAVE_H,GFREESURFACE_WAVE_V
 
     complex*16  ::   GFREESURFACE_WAVE_HH, GFREESURFACE_WAVE_HV,GFREESURFACE_WAVE_VV, &
                      GFREESURFACE_WAVE_XX, GFREESURFACE_WAVE_XY, GFREESURFACE_WAVE_XZ, &
                      GFREESURFACE_WAVE_YY, GFREESURFACE_WAVE_YZ, GFREESURFACE_WAVE_ZZ
 
     complex*16, dimension(3)  ::  GREEN_RESULT_1ST, GREEN_RESULT_2ND
     
     
     
     GREEN_RESULT_1ST(:) =  CMPLX(0.0D0, 0.0D0)
     GREEN_RESULT_2ND(:) =  CMPLX(0.0D0, 0.0D0)
     
     
     
    GREEN_1ST(:) = CMPLX(0.0D0, 0.0D0)
   
    
    ONEVOERD_TEMP = 1.0D0/THIS%DISTANCE_IMAGE_POINT    !-----------------WHERE TO UPDDATE THIS THIS%DISTANCE_IMAGE_POINT 
    ONEOVERH_TEMP = 1.0D0/THIS%HORIZONTAL_DISTANCE_R

    ONEVOERD_CUBE_TEMP = ONEVOERD_TEMP*ONEVOERD_TEMP*ONEVOERD_TEMP
 
    
    SCALE        = THIS%WAVE_NUMBER  
    SCALE_SQUARE = THIS%WAVE_NUMBER*THIS%WAVE_NUMBER
    
      if ( PRESENT( GREEN_2ND ) )then
          
           call THIS%CALCULATE_GF_INFINITE_NONDIMENSION( THIS%HORIZONTAL_DISTANCE_R,  THIS%VERTICAL_DISTANCE_V, THIS%DISTANCE_IMAGE_POINT , GREEN_RESULT_1ST, GREEN_RESULT_2ND )   !------------------HORIZONTAL COORDIANTE RESULTS------------------------!
           
      else
          
           call THIS%CALCULATE_GF_INFINITE_NONDIMENSION( THIS%HORIZONTAL_DISTANCE_R,  THIS%VERTICAL_DISTANCE_V, THIS%DISTANCE_IMAGE_POINT , GREEN_RESULT_1ST  )   !------------------HORIZONTAL COORDIANTE RESULTS------------------------!
          
      end if
      
   
!-------------------------------TRANSFER FROM HV_COORDIANE FRAME TO CARTESAN FROME---------------------!
      !---------------------DIMENSIONAL VALUE-----------------------------------------!
    
    GREEN_1ST(1) = -  SCALE*GREEN_RESULT_1ST( 1 )                          !-----------------GREEEN FUNCTION ITSELFT--------!   
    GREEN_1ST(2) = -  SCALE_SQUARE*THIS%X_DIRECTION*GREEN_RESULT_1ST( 2 )  !-------GRADIENT OF GREEN FUNCTION--X DIRECTION---!
    GREEN_1ST(3) = -  SCALE_SQUARE*THIS%Y_DIRECTION*GREEN_RESULT_1ST( 2 )  !-------GRADIENT OF GREEN FUNCTION--Y DIRECTION---!
    GREEN_1ST(4) = -  SCALE_SQUARE*GREEN_RESULT_1ST( 3 )                   !-------GRADIENT OF GREEN FUNCTION--Z DIRECTION---!
    
 
 
    if ( PRESENT( GREEN_2ND ) )then
        
           GREEN_2ND(:) = CMPLX( 0.0D0, 0.0D0 )
        
           
           
       if( DABS(THIS%HORIZONTAL_DISTANCE_R) > PROGRAM_CONSTANT%GLOBAL_TOLERANCE )then
    
       !------------------------------Second-order derivatives of the GHH, GHV, GVV--------------------!       
        SCALE_CUBE = SCALE*SCALE_SQUARE       
   !     HORIZONTAL_TEMP = 1.0D0/THIS%HORIZONTAL_DISTANCE_R
 
        
        GFREESURFACE_WAVE_XX =  THIS%X_DIRECTION*THIS%X_DIRECTION*GREEN_RESULT_2ND( 1)  + THIS%Y_DIRECTION*THIS%Y_DIRECTION*ONEOVERH_TEMP*GREEN_RESULT_1ST( 2 )
        GFREESURFACE_WAVE_XY =  THIS%X_DIRECTION*THIS%Y_DIRECTION*( GREEN_RESULT_2ND(1)  - ONEOVERH_TEMP*GREEN_RESULT_1ST( 2 ) )
        GFREESURFACE_WAVE_XZ =  THIS%X_DIRECTION*GREEN_RESULT_2ND( 2)

        GFREESURFACE_WAVE_YY =  THIS%Y_DIRECTION*THIS%Y_DIRECTION*GREEN_RESULT_2ND(1) + THIS%X_DIRECTION*THIS%X_DIRECTION*ONEOVERH_TEMP*GREEN_RESULT_1ST( 2 )
        GFREESURFACE_WAVE_YZ =  THIS%Y_DIRECTION*GREEN_RESULT_2ND( 2)
 
        GFREESURFACE_WAVE_ZZ = GREEN_RESULT_2ND( 3 )
       
        
        GREEN_2ND(1) = - SCALE_CUBE*GFREESURFACE_WAVE_XX
        GREEN_2ND(2) = - SCALE_CUBE*GFREESURFACE_WAVE_XY
        GREEN_2ND(3) = - SCALE_CUBE*GFREESURFACE_WAVE_XZ
        GREEN_2ND(4) = - SCALE_CUBE*GFREESURFACE_WAVE_YY
        GREEN_2ND(5) = - SCALE_CUBE*GFREESURFACE_WAVE_YZ
        GREEN_2ND(6) = - SCALE_CUBE*GFREESURFACE_WAVE_ZZ    
 
       
        ELSE
       
         !------------------------------Second-order derivatives of the GHH, GHV, GVV--------------------!       
        SCALE_CUBE = SCALE*SCALE_SQUARE       
   
        
        GFREESURFACE_WAVE_VV = 2.0D0*THIS%VERTICAL_DISTANCE_V*ONEVOERD_CUBE_TEMP - &
                               2.0D0*ONEVOERD_TEMP + GREEN_RESULT_1ST(1) 
        
        
        GFREESURFACE_WAVE_XX  =  CMPLX( 0.0D0, 0.0D0 )
        GFREESURFACE_WAVE_XY  =  CMPLX( 0.0D0, 0.0D0 )
        GFREESURFACE_WAVE_XZ  =  CMPLX( 0.0D0, 0.0D0 )
       GFREESURFACE_WAVE_YY   =  CMPLX( 0.0D0, 0.0D0 )
       GFREESURFACE_WAVE_YZ   =  CMPLX( 0.0D0, 0.0D0 )
       
       GFREESURFACE_WAVE_ZZ = GFREESURFACE_WAVE_VV
       
        
        GREEN_2ND(1) = - SCALE_CUBE*GFREESURFACE_WAVE_XX
        GREEN_2ND(2) = - SCALE_CUBE*GFREESURFACE_WAVE_XY
        GREEN_2ND(3) = - SCALE_CUBE*GFREESURFACE_WAVE_XZ
        GREEN_2ND(4) = - SCALE_CUBE*GFREESURFACE_WAVE_YY
        GREEN_2ND(5) = - SCALE_CUBE*GFREESURFACE_WAVE_YZ
        GREEN_2ND(6) = - SCALE_CUBE*GFREESURFACE_WAVE_ZZ    
       
        end if
        
        
    END IF
    
    
    
     end subroutine CALCULATE_GF_INFINITE  
     
     
     
     !DBAR = THIS%DISTANCE_IMAGE_POINT 
     !HBAR = THIS%HORIZONTAL_DISTANCE_R
     !YBAR = 
      subroutine CALCULATE_GF_INFINITE_NONDIMENSION( THIS, XBAR, YBAR, RBAR, GREEN_RESULT_1ST, GREEN_RESULT_2ND )
    implicit none
    class( INFINITE_GREEN_GLOBAL), intent( inout) ::  THIS
    REAL(8), INTENT( IN ) ::   XBAR, YBAR, RBAR
    COMPLEX*16, dimension(:), intent(OUT)           ::    GREEN_RESULT_1ST
    COMPLEX*16, dimension(:), intent(OUT), optional ::     GREEN_RESULT_2ND
     
     
     
   !--------------------------LOCAL VARIABLES-----------------------!
    integer       ::    METHOD_OPTION
    real(8)       ::    ONEVOERD_TEMP,ONEVOERD_CUBE_TEMP,ONEOVERH_TEMP, SCALE, SCALE_SQUARE 
    real(8)       ::    HORIZONTAL_TEMP
    complex*16    ::    GFREESURFACE_WAVE,GFREESURFACE_WAVE_H,GFREESURFACE_WAVE_V
 
     complex*16  ::   GFREESURFACE_WAVE_HH, GFREESURFACE_WAVE_HV,GFREESURFACE_WAVE_VV, &
                      GFREESURFACE_WAVE_XX, GFREESURFACE_WAVE_XY, GFREESURFACE_WAVE_XZ, &
                      GFREESURFACE_WAVE_YY, GFREESURFACE_WAVE_YZ, GFREESURFACE_WAVE_ZZ
 
   
    GREEN_RESULT_1ST(:) = CMPLX(0.0D0, 0.0D0)
    
    
    GFREESURFACE_WAVE   = THIS%L_PARAMETER + THIS%W_PARAMETER   
    
    GFREESURFACE_WAVE_H = THIS%LH_PARAMETER + THIS%WH_PARAMETER
    
    
    GFREESURFACE_WAVE_V = CMPLX( 0.0D0, 0.0D0 )
    
    ONEVOERD_TEMP = 1.0D0/RBAR
    ONEOVERH_TEMP = 1.0D0/XBAR
    
    
    ONEVOERD_CUBE_TEMP = ONEVOERD_TEMP*ONEVOERD_TEMP*ONEVOERD_TEMP
 
    !------------------------------BOTH ARE CORRECT--------------------------------!
    METHOD_OPTION = 2
    select case(METHOD_OPTION)
 
    case(1)
   
      GFREESURFACE_WAVE_V = GFREESURFACE_WAVE - 2.0D0*ONEVOERD_TEMP  
      
     case default
 
       GFREESURFACE_WAVE_V = THIS%LV_PARAMETER + THIS%WV_PARAMETER
 
    end select
    
    
    
  !   SCALE        = THIS%WAVE_NUMBER  
  !  SCALE_SQUARE = THIS%WAVE_NUMBER*THIS%WAVE_NUMBER
    
    
    if( XBAR <= PROGRAM_CONSTANT%DISTANCE_TOLERENCE )then
        
    GREEN_RESULT_1ST(1) =  GFREESURFACE_WAVE    !-----------------GREEEN FUNCTION ITSELFT--------!    
    GREEN_RESULT_1ST(2) =  0.0D0    !-----DF_DH------------------!
    GREEN_RESULT_1ST(3) =  GFREESURFACE_WAVE_V   !-----DF_DV  (WHERE V= Z + ZITA)------------------!     
        
    else
    GREEN_RESULT_1ST(1) =  GFREESURFACE_WAVE    !-----------------GREEEN FUNCTION ITSELFT--------!    
    GREEN_RESULT_1ST(2) =  GFREESURFACE_WAVE_H    !-----DF_DH------------------!
    GREEN_RESULT_1ST(3) =  GFREESURFACE_WAVE_V   !-----DF_DV  (WHERE V= Z + ZITA)------------------!   
    end if
    
    

    
    
 
 
    if ( PRESENT(GREEN_RESULT_2ND) )then
        
        GREEN_RESULT_2ND(:) = CMPLX( 0.0D0, 0.0D0 )
   
 
    GFREESURFACE_WAVE_VV = 2.0D0*YBAR*ONEVOERD_CUBE_TEMP -   2.0D0*ONEVOERD_TEMP + GFREESURFACE_WAVE   
  
    
    if(XBAR<= PROGRAM_CONSTANT%DISTANCE_TOLERENCE )then
 
     GREEN_RESULT_2ND(1 ) = CMPLX( 0.0D0, 0.0D0 )
     GREEN_RESULT_2ND(2 ) = CMPLX( 0.0D0, 0.0D0 )
     GREEN_RESULT_2ND(3 ) = GFREESURFACE_WAVE_VV      
        
    else
        
             !------------------------------Second-order derivatives of the GHH, GHV, GVV--------------------!       
       
   !     HORIZONTAL_TEMP = 1.0D0/THIS%HORIZONTAL_DISTANCE_R
        
        GFREESURFACE_WAVE_HH = - 2.0D0*YBAR*ONEVOERD_CUBE_TEMP + &
                                 2.0D0*ONEVOERD_TEMP -  &
                                 GFREESURFACE_WAVE - ONEOVERH_TEMP*GFREESURFACE_WAVE_H
        
        GFREESURFACE_WAVE_HV = 2.0D0*XBAR*ONEVOERD_CUBE_TEMP + GFREESURFACE_WAVE_H
        
    
        
    end if
    
         
     GREEN_RESULT_2ND(1 ) = GFREESURFACE_WAVE_HH
     GREEN_RESULT_2ND(2 ) = GFREESURFACE_WAVE_HV  
     GREEN_RESULT_2ND(3 ) = GFREESURFACE_WAVE_VV  
    
    end if
    
    
    
     end subroutine CALCULATE_GF_INFINITE_NONDIMENSION  
     
     
 
    
     subroutine CALCULATE_GF_INFINITE_SOURCESOURCE( THIS,SINGULARITY_FLAG, GREEN_1ST, GREEN_2ND )
    implicit none
    class( INFINITE_GREEN_GLOBAL), intent( inout) ::  THIS
    integer, intent( in )::  SINGULARITY_FLAG
    COMPLEX*16, dimension(:), intent(OUT)  ::   GREEN_1ST
    COMPLEX*16, dimension(:), intent(OUT), optional ::     GREEN_2ND
     
   
   
     call THIS%CALCULATE_GF( SINGULARITY_FLAG, GREEN_1ST, GREEN_2ND )   !------------FIELD AND FILED--------!
   
   GREEN_1ST(2) = - GREEN_1ST(2)
   GREEN_1ST(3) = - GREEN_1ST(3)
 
  
  
     end subroutine CALCULATE_GF_INFINITE_SOURCESOURCE   
     
     
   subroutine CALCULATE_GF_INFINITE_FIELDSOURCE( THIS, SINGULARITY_FLAG, GREEN_1ST, GREEN_2ND )
    implicit none
    class( INFINITE_GREEN_GLOBAL), intent( inout) ::  THIS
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
     
     subroutine PLOT_DIAGRAM( THIS, G_REAL, GH_REAL, GV_REAL )
     implicit none
     class( INFINITE_GREEN_GLOBAL ), intent(in) ::THIS
     
     real(8), dimension(:), intent(out) :: G_REAL
     real(8), dimension(:), intent(out) :: GH_REAL
     real(8), dimension(:), intent(out) :: GV_REAL
     
     G_REAL(1) = real(  THIS%L_PARAMETER)
     G_REAL(2) = real(  THIS%W_PARAMETER)
     G_REAL(3) = G_REAL(1)  + G_REAL(2)
     
     GH_REAL(1) = real(  THIS%LH_PARAMETER)
     GH_REAL(2) = real(  THIS%WH_PARAMETER)
     GH_REAL(3) = GH_REAL(1)  + GH_REAL(2)
     
     GV_REAL(1) = real(  THIS%LV_PARAMETER)
     GV_REAL(2) = real(  THIS%WV_PARAMETER)
     GV_REAL(3) = GV_REAL(1)  + GV_REAL(2)
     
     end subroutine PLOT_DIAGRAM
     
     
       subroutine PLOT_DIAGRAM2( THIS, GREEN_1ST )
     implicit none
     class( INFINITE_GREEN_GLOBAL ), intent(in) ::THIS
     
     real(8), dimension(:), intent(out) :: GREEN_1ST
 
   integer       ::   METHOD_OPTION
    real(8)       ::   ONEVOERD_TEMP,ONEVOERD_CUBE_TEMP,ONEOVERH_TEMP, SCALE, SCALE_SQUARE 
    real(8)       ::   SCALE_CUBE,HORIZONTAL_TEMP
    complex*16    ::   GFREESURFACE_WAVE,GFREESURFACE_WAVE_H,GFREESURFACE_WAVE_V
    
    
      GREEN_1ST(:) = CMPLX(0.0D0, 0.0D0)
 
    GFREESURFACE_WAVE   = THIS%L_PARAMETER + THIS%W_PARAMETER   
    
    GFREESURFACE_WAVE_H = THIS%LH_PARAMETER + THIS%WH_PARAMETER
  
    GFREESURFACE_WAVE_V = CMPLX( 0.0D0, 0.0D0 )
    
    ONEVOERD_TEMP = 1.0D0/THIS%DISTANCE_IMAGE_POINT
    ONEOVERH_TEMP = 1.0D0/THIS%HORIZONTAL_DISTANCE_R
    
    
    ONEVOERD_CUBE_TEMP = ONEVOERD_TEMP*ONEVOERD_TEMP*ONEVOERD_TEMP
 
    
    METHOD_OPTION = 1
    select case(METHOD_OPTION)
 
    case(1)
   
      GFREESURFACE_WAVE_V = GFREESURFACE_WAVE - 2.0D0*ONEVOERD_TEMP  
      
     case default
 
       GFREESURFACE_WAVE_V = THIS%LV_PARAMETER + THIS%WV_PARAMETER
 
    end select
    
    SCALE        = THIS%WAVE_NUMBER  
    SCALE_SQUARE = THIS%WAVE_NUMBER*THIS%WAVE_NUMBER
    
    
    
    GREEN_1ST(1) = -   GFREESURFACE_WAVE    !-----------------GREEEN FUNCTION ITSELFT--------!
    GREEN_1ST(2) = -   GFREESURFACE_WAVE_H  !-------GRADIENT OF GREEN FUNCTION--X DIRECTION---!
    GREEN_1ST(3) = -   GFREESURFACE_WAVE_V    
     
    
    
       end subroutine PLOT_DIAGRAM2
                                                                 
      subroutine CALCULATE_GF_HORIZONTALINFINITENONDIMENSION_SEPERATE( THIS, XBAR, YBAR,DBAR, GREEN_1ST_HRV, GREEN_2ND_HRV  ) 
      implicit none
      
      class( INFINITE_GREEN_GLOBAL ), intent(inout) ::THIS
    real(8), intent( in ) ::  XBAR, YBAR,DBAR
     COMPLEX*16, dimension(:), intent(out) :: GREEN_1ST_HRV
     COMPLEX*16, dimension(:), intent(out),OPTIONAL :: GREEN_2ND_HRV
         
    !----------------------LOCAL VARIABLES--------------------------!
 
     
     call THIS%UPDATE_INFORMAITON_INFINITE_TYPE2(   XBAR,  YBAR, DBAR )  !-------------------------CALCULATE NONDIMENSION VARIABLES-----------------!

   
        if ( PRESENT( GREEN_2ND_HRV ) )then
          
           call THIS%CALCULATE_GF_INFINITE_NONDIMENSION( XBAR,  YBAR, DBAR, GREEN_1ST_HRV, GREEN_2ND_HRV )
           
          
      else
          
           call THIS%CALCULATE_GF_INFINITE_NONDIMENSION( XBAR,  YBAR, DBAR, GREEN_1ST_HRV  )
          
      end if
      
 
      
      
      end subroutine CALCULATE_GF_HORIZONTALINFINITENONDIMENSION_SEPERATE     
      
      
      
 
      subroutine CALCULATE_GF_HORIZONTALINFINITENONDIMENSION( THIS, SINGULARITY_FLAG, GREEN_1ST_HRV, GREEN_2ND_HRV  ) 
      implicit none
      
      class( INFINITE_GREEN_GLOBAL ), intent(inout) ::THIS
 !    REAL(8), INTENT( IN )  ::  XBAR,  YBAR, DBAR
      integer, intent(in )::  SINGULARITY_FLAG
     COMPLEX*16, dimension(:), intent(out) :: GREEN_1ST_HRV
     COMPLEX*16, dimension(:), intent(out),OPTIONAL :: GREEN_2ND_HRV
         
    !----------------------LOCAL VARIABLES--------------------------!
     real(8) ::  SCALE, SCALE_SQUARE, SCALE_CUBE
     
 !   SCALE        = THIS%WAVE_NUMBER  
 !   SCALE_SQUARE = THIS%WAVE_NUMBER*THIS%WAVE_NUMBER
 !   SCALE_CUBE = SCALE_SQUARE*SCALE
     
     
     
     if ( PRESENT( GREEN_2ND_HRV ) )then
          
           call THIS%CALCULATE_GF_INFINITE_NONDIMENSION( THIS%HORIZONTAL_DISTANCE_R,  THIS%VERTICAL_DISTANCE_V, THIS%DISTANCE_IMAGE_POINT, GREEN_1ST_HRV, GREEN_2ND_HRV )
           
           GREEN_2ND_HRV(:) = GREEN_2ND_HRV(:) 
      else
          
           call THIS%CALCULATE_GF_INFINITE_NONDIMENSION( THIS%HORIZONTAL_DISTANCE_R,  THIS%VERTICAL_DISTANCE_V, THIS%DISTANCE_IMAGE_POINT, GREEN_1ST_HRV  )
          
      end if
      
      
    !   GREEN_1ST_HRV(1) = SCALE*GREEN_1ST_HRV(1)         !-------------------ALREAY SCALE VALUE-----------------!
    !   GREEN_1ST_HRV(2) = SCALE_SQUARE*GREEN_1ST_HRV(2) 
    !   GREEN_1ST_HRV(3) = SCALE_SQUARE*GREEN_1ST_HRV(3) 
      
      
      end subroutine CALCULATE_GF_HORIZONTALINFINITENONDIMENSION
      
      
      
      
      
    end module INFINITE_DEPTH_GREEN_MODULE 