MODULE TIME_DOMIAN
    USE OMP_LIB
    
    IMPLICIT NONE
    
    
  TYPE TIME_TYPE
      
        REAL(8)  ::   INITIAL_TIME 
        
  contains
  
        procedure ::  CALCULATE_TIME,  CALCULATE_INITIAL_TIME
  
  END TYPE TIME_TYPE
 
  TYPE( TIME_TYPE ),    PUBLIC     ::    SYSTEM_TIME




    CONTAINS
    
    
    SUBROUTINE CALCULATE_INITIAL_TIME( THIS )
    
    IMPLICIT NONE
    class( TIME_TYPE), intent( inout ) ::  THIS
    
    
       SYSTEM_TIME%INITIAL_TIME = OMP_GET_WTIME()
    
    
    
    END SUBROUTINE CALCULATE_INITIAL_TIME
    
    
    
    
    SUBROUTINE CALCULATE_TIME(   THIS, TIME_OUTPUT ) 
        IMPLICIT NONE
      class( TIME_TYPE), intent( in ) ::  THIS

    
 
    REAL(8),  INTENT( OUT )  :: TIME_OUTPUT
    
    
   TIME_OUTPUT = OMP_GET_WTIME() - SYSTEM_TIME%INITIAL_TIME
 
    END SUBROUTINE CALCULATE_TIME
    
    
    
    
    
    END MODULE TIME_DOMIAN