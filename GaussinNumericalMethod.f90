 module GAUSS_BASIC_MODULE
    
    implicit none
    
  type :: ADAPTIVE_INTERVAL
        real(8) :: A_VALUE
        real(8) :: B_VALUE
        real(8) :: tol
        integer :: level
        
    end type ADAPTIVE_INTERVAL
    
    
    type GAUSS_BASIC_TYPE    
        
        integer, PUBLIC                              ::  NUMBER_POINTS  = 10
        real(8),  PUBLIC, dimension(:), ALLOCATABLE  ::  SEEDS_POINT 
        real(8),  PUBLIC,  dimension(:), ALLOCATABLE ::  WEIGHTS_POINT 
        LOGICAL,  PUBLIC                             ::  SEEDS_FORMING_FLAG  = .FALSE.
        
    contains
   
    procedure   ::   ALLCOATE_ARRAY
    procedure   ::   CALCUATE_SEEDS_WEIGHTS
    
    
    end type GAUSS_BASIC_TYPE 
    
    contains
    
    subroutine ALLCOATE_ARRAY( THIS, NUMBER_POINTS )
    class(GAUSS_BASIC_TYPE), intent( inout) :: THIS
    integer,   optional,   intent( in ) ::  NUMBER_POINTS
    
 !-----------------LOCAL VARIABLE---------------------!   
    
    integer  ::    ALLCOATE_ARRAY_FLAG
    
    
   if( PRESENT(NUMBER_POINTS )  )then
       THIS%NUMBER_POINTS = NUMBER_POINTS 
   end if
   
   
    
    if( THIS%SEEDS_FORMING_FLAG == .TRUE.   )then
  
       deallocate(THIS%SEEDS_POINT,  THIS%WEIGHTS_POINT,   stat =  ALLCOATE_ARRAY_FLAG )
    
           if( ALLCOATE_ARRAY_FLAG /=0 )then
               
              write(*,*)  'ERROR IN DEALLOCATE ERROR GAUSS INTEGRATION METHOD' 
              PAUSE
              
           end if 
 
    end if
    
    allocate( THIS%SEEDS_POINT( THIS%NUMBER_POINTS),   THIS%WEIGHTS_POINT( THIS%NUMBER_POINTS), &
            stat =  ALLCOATE_ARRAY_FLAG )
    
    if( ALLCOATE_ARRAY_FLAG /=0 )then
        
       write(*,*)  'ALLOCATE ERROR GAUSS INTEGRATION METHOD' 
       PAUSE
       
    end if
    
    THIS%SEEDS_POINT(:) = 0.0D0
    THIS%WEIGHTS_POINT(:) = 0.0D0
    
    THIS%SEEDS_FORMING_FLAG = .TRUE. 
    
    
    end  subroutine ALLCOATE_ARRAY
    
    
    
    subroutine CALCUATE_SEEDS_WEIGHTS( THIS  )
    class(GAUSS_BASIC_TYPE), intent( inout) :: THIS
  !  integer,      intent( in ) ::  NUMBER_POINTS
    
    
    end  subroutine CALCUATE_SEEDS_WEIGHTS
   
    
 
    
    
    
    
 end module GAUSS_BASIC_MODULE    
    
    
    
    
    
    
   
    
    
    
    
   