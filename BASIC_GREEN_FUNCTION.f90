module BASIC_GREENFUNCTION_MODULE
  implicit none
  
  
      type GREEN_FUCNTION_DATATYPE
        
        complex*16 ::  GREEN
        complex*16,dimension(3)  ::  GREEN_FIELD_1ST
        complex*16,dimension(3)  ::  GREEN_SOURCE_1ST
        complex*16,dimension(6)  ::  GREEN_FIELD_2ND
        complex*16,dimension(6)  ::  GREEN_FIELDSOURCE_2ND
        
        complex*16, dimension(3) ::  GREEN_HRV_1ST
        complex*16, dimension(3) ::  GREEN_HRV_2ND
        
    end type GREEN_FUCNTION_DATATYPE
  
      type  NONDIMENSON_DATA
        
     REAL(8) :: R_BAR  
     REAL(8) :: Z_BAR  
     REAL(8) :: ZITA_BAR  
     REAL(8) :: NU_BAR    !-----------CAPTICAL K BAR 
     REAL(8) :: WAVE_NUMBER_BAR    !------K0_BAR
 
  end type NONDIMENSON_DATA
  
  
    type  BASIC_GREEN_FREESURFACE
        
        integer ::   GREEN_FUNCTION_FLAG  = 1   !-------------1 INFINITE WATER DEPTH------------!
                                                 !-------------2 FINITE WATER DEPTH------------! 
       
        real(8)   ::   HORIZONTAL_DISTANCE_R  
        real(8)   ::   VERTICAL_DISTANCE_V  
        real(8)   ::   DISTANCE_REAL_POINT
        real(8)   ::   DISTANCE_IMAGE_POINT
        real(8)   ::   X_DIRECTION
        real(8)   ::   Y_DIRECTION
 
    contains
    
      procedure  ::   UPDATE_FILED_SOURCE_INFORMATION
      procedure  ::   CALCULATE_GF
      procedure  ::   CALCULATE_GF_FIELDSOURCE
      procedure  ::   CALCULATE_GF_SOURCE
      procedure  ::   CALCULATE_GF_HORIZONTAL
      procedure  ::   CALCULATE_GF_HORIZONTAL_SEPERATE
    !  procedure  ::   CALCULATE_GF_HORIZONTAL_SEPERATEREAL
      
      
    End type BASIC_GREEN_FREESURFACE
    
    contains
    
    
    subroutine UPDATE_FILED_SOURCE_INFORMATION(THIS, WAVE_NUMBER, POSITION_FIELD, POSITION_SOURCE )
    implicit none
    class( BASIC_GREEN_FREESURFACE), intent( inout) ::  THIS
    real(8), dimension(:), intent( in )  ::  WAVE_NUMBER
    real(8), dimension(:), intent(in)  ::   POSITION_FIELD
    real(8),dimension(:),  intent(in)   ::   POSITION_SOURCE
    !----------------------LOCAL VARIABLES-------------------!
    
  ! real(8)  ::  DX, DY, DZ
  ! DX = POSITION_FIELD(1) - POSITION_SOURCE(1)
  ! DY = POSITION_FIELD(2) - POSITION_SOURCE(2)
  ! DZ = POSITION_FIELD(3) - POSITION_SOURCE(3)
  ! 
  ! THIS%VERTICAL_DISTNACE_V = POSITION_FIELD(3) + POSITION_SOURCE(3)   !---------------IMAGE POINTS-----------!
  ! 
  ! THIS%HORIZONTAL_DISTANCE_R = DSQRT(  DX*DX + DY*DY )
  ! THIS%DISTANCE_REAL_POINT   = DSQRT(  THIS%HORIZONTAL_DISTANCE_R*THIS%HORIZONTAL_DISTANCE_R + &
  !                                      DZ*DZ )
  ! THIS%DISTANCE_IMAGE_POINT   = DSQRT(  THIS%HORIZONTAL_DISTANCE_R*THIS%HORIZONTAL_DISTANCE_R  + &
  !                                       THIS%VERTICAL_DISTNACE_V*THIS%VERTICAL_DISTNACE_V )
    
    end subroutine UPDATE_FILED_SOURCE_INFORMATION
    
    
    subroutine CALCULATE_GF( THIS, SINGULARITY_FLAG, GREEN_1ST, GREEN_2ND  )
    implicit none
    class( BASIC_GREEN_FREESURFACE), intent( inout) ::  THIS
    INTEGER,                  intent( in )   :: SINGULARITY_FLAG
    COMPLEX*16, dimension(:), intent( OUT)   ::   GREEN_1ST
    COMPLEX*16, dimension(:), intent( OUT), optional ::     GREEN_2ND
   
    
    GREEN_1ST(:) = CMPLX(0.0D0, 0.0D0)
    
    if ( PRESENT(GREEN_2ND) )then
  GREEN_2ND(:) = CMPLX(0.0D0, 0.0D0)
        
    end if
    
    end subroutine CALCULATE_GF
    
   subroutine CALCULATE_GF_FIELDSOURCE( THIS,SINGULARITY_FLAG, GREEN_1ST, GREEN_2ND )
    implicit none
    class( BASIC_GREEN_FREESURFACE), intent( inout) ::  THIS
    INTEGER,                  intent( in )   :: SINGULARITY_FLAG
    COMPLEX*16, dimension(:), intent(OUT)  ::   GREEN_1ST
    COMPLEX*16, dimension(:), intent(OUT), optional ::     GREEN_2ND
    
    GREEN_1ST(:) = CMPLX(0.0D0, 0.0D0)
    
    if ( PRESENT(GREEN_2ND) )then
   GREEN_2ND(:) = CMPLX(0.0D0, 0.0D0)
        
    end if
    
   end subroutine CALCULATE_GF_FIELDSOURCE
   
   
    subroutine CALCULATE_GF_SOURCE( THIS, SINGULARITY_FLAG, GREEN_1ST, GREEN_2ND )
    implicit none
    class( BASIC_GREEN_FREESURFACE), intent( inout) ::  THIS
     INTEGER,                  intent( in )   :: SINGULARITY_FLAG
    COMPLEX*16, dimension(:), intent(OUT)  ::   GREEN_1ST
    COMPLEX*16, dimension(:), intent(OUT), optional ::     GREEN_2ND
    
    GREEN_1ST(:) = CMPLX(0.0D0, 0.0D0)
    
    if ( PRESENT(GREEN_2ND) )then
        
     GREEN_2ND(:) = CMPLX(0.0D0, 0.0D0)
        
    end if
    
    end subroutine CALCULATE_GF_SOURCE
    
    
    
    
    subroutine CALCULATE_GF_HORIZONTAL(   THIS,SINGULARITY_FLAG,  GREEN_1ST_HRV , GREEN_2ND_HRV  )     
   implicit none
    class( BASIC_GREEN_FREESURFACE), intent( inout) ::  THIS
    integer, intent(in )       ::  SINGULARITY_FLAG
    
    COMPLEX*16, dimension(:), intent(OUT)  ::   GREEN_1ST_HRV 
    COMPLEX*16, dimension(:), intent(OUT), optional ::     GREEN_2ND_HRV 
 
     GREEN_1ST_HRV(:) = CMPLX( 0.0D0, 0.0D0 )
     GREEN_2ND_HRV(:) = CMPLX( 0.0D0, 0.0D0 )
     
     
    end subroutine CALCULATE_GF_HORIZONTAL
    
        subroutine CALCULATE_GF_HORIZONTAL_SEPERATE(   THIS,XBAR, YBAR, DBAR,  GREEN_1ST_HRV , GREEN_2ND_HRV  )     
   implicit none
    class( BASIC_GREEN_FREESURFACE), intent( inout) ::  THIS
    real(8), intent(in) :: XBAR, YBAR,DBAR
    COMPLEX*16, dimension(:), intent(OUT)  ::   GREEN_1ST_HRV 
    COMPLEX*16, dimension(:), intent(OUT), optional ::     GREEN_2ND_HRV 
 
     GREEN_1ST_HRV(:) = CMPLX( 0.0D0, 0.0D0 )
     GREEN_2ND_HRV(:) = CMPLX( 0.0D0, 0.0D0 )
     
     
        end subroutine CALCULATE_GF_HORIZONTAL_SEPERATE
    
        
 !       subroutine CALCULATE_GF_HORIZONTAL_SEPERATEREAL(   THIS,XBAR, YBAR, DBAR,  GREEN_1ST_HRV , GREEN_2ND_HRV  )     
 ! implicit none
 !  class( BASIC_GREEN_FREESURFACE), intent( inout) ::  THIS
 !  real(8), intent(in) :: XBAR, YBAR,DBAR
 !  COMPLEX*16, dimension(:), intent(OUT)  ::   GREEN_1ST_HRV 
 !  COMPLEX*16, dimension(:), intent(OUT), optional ::     GREEN_2ND_HRV 
 !
 !   GREEN_1ST_HRV(:) = CMPLX( 0.0D0, 0.0D0 )
 !   GREEN_2ND_HRV(:) = CMPLX( 0.0D0, 0.0D0 )
 !   
 !   
 !      end subroutine CALCULATE_GF_HORIZONTAL_SEPERATEREAL       
        
    
    end module BASIC_GREENFUNCTION_MODULE
