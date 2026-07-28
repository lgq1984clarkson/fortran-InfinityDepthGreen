    MODULE  MODEL_CONSTANT_PARAMTERS
    
    
     IMPLICIT NONE
     
     
     TYPE  WALL_EFFECT
         
         INTEGER     ::   SOLVER_APPROACH  = 1           !----1 FOR THE IMAGE METHOD, 2 FOR THE MODIFIED GREEN FUNCTION--------------!
         INTEGER     ::   IMAGE_MIRROR_FLAG  = 4         
         INTEGER     ::   WALL_X_FLAG  = 2               !----------DEDAULT TURN OFF------!
         INTEGER     ::   WALL_Y_FLAG  = 2               !----------DEDAULT TURN OFF------!
         REAL(8)     ::   WALL_ALONGX_POSITION = 0.0D0
         REAL(8)     ::   WALL_ALONGY_POSITION = 0.0D0
         REAL(8)     ::   SIGN_PARAMETER = 1.0D0         !-------------------1 GREEN FUNCTION OF THE FIRST KIND, 2 NEWMAN BOUNDARY CONDITION----------------------!
         
    END TYPE WALL_EFFECT
     
     
     type  VISCOUS_EFFECT_TYPE
         
         real(8)  ::    GA_VALUE = 0.0   !-----INERTIAL TERM
         real(8)  ::    GB_VALUE = 50.0  !-----LOCAL DISSIPATION AND DRAG COEFFIENT
         
         
    end type  VISCOUS_EFFECT_TYPE
     
    TYPE CONSTANT_TYPE    
        
        INTEGER        ::    SCALE_FACTOR_KERNEL
        INTEGER        ::    INTEGRATION_POINT_METHODTYPE
        INTEGER        ::    NUMBER_INTEGRATION_POINT
        
        LOGICAL        ::    KERNELFUNCTION_HIGHFREQUENCY_FLAG
        
         REAL(8)        ::    DEPTH_CONSTANT
         REAL(8)        ::    FLUID_MATERIAL_DENSITY
         REAL(8)        ::    GRAVITY_CONSTANT = 9.806550D0
         REAL(8)        ::    SCALE_FACTOR
         
         
         REAL(8)        ::    TIMEDECAY_KERNEL_RADIATION
         REAL(8)        ::    TIMEDECAY_KERNEL_DIFFRACTION
         real(8)        ::     DISTANCE_TOLERENCE = 1.0E-6
         real(8)        ::     GLOBAL_TOLERANCE = 1.0E-10
         real(8)        ::     GLOBAL_TOLERANCE_FUNCTION = 1.0E-15
         
         REAL(8)        ::     NONDIMENSION_CHARACTERISTIC_LENGTH
         REAL(8)        ::     PI_CONSTANT   =  2.0D0*DASIN(1.0D0)   
          REAL(8)       ::    ONEOVER_PI_CONSTANT   =  1.0D0/( 2.0D0*DASIN(1.0D0) ) 
         REAL(8)        ::    M2PI_CONSTANT =  2.0D0*( 2.0D0*DASIN(1.0D0) )  
         
         COMPLEX*16     ::    UNIT_VALUE_IMAGE = CMPLX(0.0, 1.0D0 )
         
         TYPE( VISCOUS_EFFECT_TYPE)     ::   VISCOUS_EFFECT
         TYPE( WALL_EFFECT )            ::   OREGEN_WALL_PARAMETER
        
    
    END TYPE CONSTANT_TYPE
    
   
    TYPE  BEM_TYPE

        INTEGER   ::    NUMBER_SOLVER = 2
        
        INTEGER, DIMENSION(:), ALLOCATABLE   ::   BEM_COMPARISON_TYPEFLAG
        
        INTEGER   ::   ACTIVE_BEM_SOLVER
        
        
   END TYPE BEM_TYPE
    
   
 
    TYPE( CONSTANT_TYPE ),   PUBLIC   ::    PROGRAM_CONSTANT
    
    TYPE( BEM_TYPE ),   PUBLIC    :: PROGRAM_BEMSOLVER_TYPE
     
    
    
    
    
    PUBLIC   ::     ALLOCATE_SOLVER,  CHECK_STATUS_BEMSOLVER
    
    
    CONTAINS
    
    
    SUBROUTINE ALLOCATE_SOLVER
    IMPLICIT NONE
    
     INTEGER   ::   ALLOCATE_ARRAY_FLAG
     
     
     ALLOCATE( PROGRAM_BEMSOLVER_TYPE%BEM_COMPARISON_TYPEFLAG( PROGRAM_BEMSOLVER_TYPE%NUMBER_SOLVER ), &
         
              STAT = ALLOCATE_ARRAY_FLAG )
     
     
     IF( ALLOCATE_ARRAY_FLAG /= 0)THEN
         
         WRITE(*,*)  'ERROR IN ALLOCATING THE BEM_SOLVER COMPARISON '
         
         PAUSE
         
     END IF
     
    
    
    END SUBROUTINE ALLOCATE_SOLVER
    
    
    
    SUBROUTINE  CHECK_STATUS_BEMSOLVER
    
    IMPLICIT NONE
    
    INTEGER   ::   COUNT,II
    
    
    COUNT = 0
    
    DO II = 1, PROGRAM_BEMSOLVER_TYPE%NUMBER_SOLVER
        
        IF( PROGRAM_BEMSOLVER_TYPE%BEM_COMPARISON_TYPEFLAG( II ) == 1 )THEN
            
            
           COUNT = COUNT + 1 
         
        END IF
        
        
    END DO
    
    
    IF(   COUNT  /= 1 )THEN
        
        WRITE(*,*)  'YOU ONLY HAVE TO CHOOSE ONE BEM TYPE'
        PAUSE
    END IF
    
    
      DO II = 1, PROGRAM_BEMSOLVER_TYPE%NUMBER_SOLVER
        
        IF( PROGRAM_BEMSOLVER_TYPE%BEM_COMPARISON_TYPEFLAG( II ) == 1 )THEN
        
           PROGRAM_BEMSOLVER_TYPE%ACTIVE_BEM_SOLVER  =  II
         
        END IF
        
        
    END DO  
    
    
    END SUBROUTINE CHECK_STATUS_BEMSOLVER
    
    
    
    END  MODULE  MODEL_CONSTANT_PARAMTERS
    
    
  
    
    
    
 