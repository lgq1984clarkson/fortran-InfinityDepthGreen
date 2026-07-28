program TEST_GREENFUNCTION_CPU
    use INFINITE_DEPTH_GREEN_MODULE
    USE INFINITE_DEPTH_GREEN_MODULE_GAUSS
    use TIME_DOMIAN
  !  use chebyshev2d_module
    use omp_lib
    
   implicit NONE
   
  class(INFINITE_GREEN_GLOBAL), allocatable  :: INFINITE_GLOBAL
  class( INFINITE_GREEN_GAUSS ), allocatable :: INFINITE_GAUSS_GLAU
  class( INFINITE_GREEN_GAUSS ), allocatable :: INFINITE_GAUSS_GLEN
  class( INFINITE_GREEN_GAUSS ), allocatable :: INFINITE_GAUSS_GLENADAPTIVE 
  class( TIME_TYPE ), allocatable   ::  TIME
!  class( Chebyshev2D), allocatable   ::  GAUSS_CHEBYSHEV2D
    
  
  
  integer  ::  ALLOCATE_ARRAY, GAUSS_METHOD_FLAG,FILE_ID,ALLOCATE_ARRAY_FLAG,DEALLOCATE_ARRAY_FLAG
   integer  ::  JJ, KK,LL, NUMBER_SEEDS_GAUSS
    real(8) :: X_MIN, X_MAX, Y_MIN, Y_MAX, X_STEP, Y_STEP, Y_INPUT, X_INPUT,D_INPUT, X_TARGET, Y_TARGET
    real(8)  ::  CPU_TIME
    character*1000 FILENAME
    
    INTEGER  ::  NUMBER_NODE  ,THREAD_ID ,TOTAL_DOF_DEGREE
    
    real(8),dimension(6) ::GREEN_HV_MG
    
    COMPLEX*16, dimension(:,:), ALLOCATABLE :: GREEN_HV_1ST_M1, GREEN_HV_2ND_M1, GREEN_HV_1ST_M2, GREEN_HV_2ND_M2,GREEN_HV_1ST_M3, GREEN_HV_2ND_M3, &
                                GREEN_HV_1ST_MG, GREEN_HV_2ND_MG
    
    allocate(   TIME, INFINITE_GLOBAL, INFINITE_GAUSS_GLAU,INFINITE_GAUSS_GLEN, INFINITE_GAUSS_GLENADAPTIVE , stat =  ALLOCATE_ARRAY )
    
    
    if( ALLOCATE_ARRAY /= 0)then
        
        write(*,*)  "ERROR IN ALLCATING THE VECTOR "
        pause
        
    end if
    
 
 
    
    call INFINITE_GLOBAL%ALLOCATE_REQUIRED_FUNCTION
    
    GAUSS_METHOD_FLAG = 1
  NUMBER_SEEDS_GAUSS = 125
    CALL INFINITE_GAUSS_GLAU%ALLOCATE_REQUIRED_FUNCTION( GAUSS_METHOD_FLAG,NUMBER_SEEDS_GAUSS )
    
    
    GAUSS_METHOD_FLAG = 2 
    NUMBER_SEEDS_GAUSS = 125
    CALL INFINITE_GAUSS_GLEN%ALLOCATE_REQUIRED_FUNCTION( GAUSS_METHOD_FLAG,NUMBER_SEEDS_GAUSS )
    
      GAUSS_METHOD_FLAG = 3
      NUMBER_SEEDS_GAUSS = 8
    CALL INFINITE_GAUSS_GLENADAPTIVE%ALLOCATE_REQUIRED_FUNCTION( GAUSS_METHOD_FLAG, NUMBER_SEEDS_GAUSS )  
    

    FILE_ID = 12000
    FILENAME = 'CHEBYSHEV.BIN'
!INFINITE_GAUSS_GLENADAPTIVE
     NUMBER_NODE = 200
     TOTAL_DOF_DEGREE = NUMBER_NODE*NUMBER_NODE
    X_MIN = 0.0010
    X_MAX = 22.00D0
    
    Y_MIN = 0.0010
    Y_MAX = 15.0D0
    X_TARGET = 0.0010
    Y_TARGET = 0.0010
    
   !CALL GAUSS_CHEBYSHEV2D%get_or_rebuild_chebyshev(INFINITE_GAUSS_GLENADAPTIVE,   FILENAME, X_MIN, X_MAX, Y_MIN, Y_MAX, X_TARGET, Y_TARGET  )
    


    X_STEP = ( X_MAX - X_MIN)/(NUMBER_NODE - 1)
    Y_STEP = (Y_MAX - Y_MIN)/(NUMBER_NODE - 1)
    open(2000, file = 'CPU_TIME.DAT' )
    
    
    
  open(100, file = 'FORTRAN_G_FUNCTION_MG.DAT' )
  open(101, file = 'FORTRAN_G_FUNCTION_MG1STDX.DAT' )  
  open(102, file = 'FORTRAN_G_FUNCTION_MG1STDY.DAT' )
  open(103, file = 'FORTRAN_G_FUNCTION_MG2NDDXDX.DAT' )  
  open(104, file = 'FORTRAN_G_FUNCTION_MG2NDDXDY.DAT' ) 
  open(105, file = 'FORTRAN_G_FUNCTION_MG2NDDYDY.DAT' ) 
                
  open(200, file = 'FORTRAN_G_FUNCTION_M1.DAT' )
  open(201, file = 'FORTRAN_G_FUNCTION_M11STDX.DAT' )  
  open(202, file = 'FORTRAN_G_FUNCTION_M11STDY.DAT' )
  open(203, file = 'FORTRAN_G_FUNCTION_M12NDDXDX.DAT' )  
  open(204, file = 'FORTRAN_G_FUNCTION_M12NDDXDY.DAT' ) 
  open(205, file = 'FORTRAN_G_FUNCTION_M12NDDYDY.DAT' )  
                 
  open(300, file = 'FORTRAN_G_FUNCTION_M2.DAT' )
  open(301, file = 'FORTRAN_G_FUNCTION_M21STDX.DAT' )  
  open(302, file = 'FORTRAN_G_FUNCTION_M21STDY.DAT' )
  open(303, file = 'FORTRAN_G_FUNCTION_M22NDDXDX.DAT' )  
  open(304, file = 'FORTRAN_G_FUNCTION_M22NDDXDY.DAT' ) 
  open(305, file = 'FORTRAN_G_FUNCTION_M22NDDYDY.DAT' )  
             
            
  open(400, file = 'FORTRAN_G_FUNCTION_M3.DAT' )
  open(401, file = 'FORTRAN_G_FUNCTION_M31STDX.DAT' )  
  open(402, file = 'FORTRAN_G_FUNCTION_M31STDY.DAT' )
  open(403, file = 'FORTRAN_G_FUNCTION_M32NDDXDX.DAT' )  
  open(404, file = 'FORTRAN_G_FUNCTION_M32NDDXDY.DAT' ) 
  open(405, file = 'FORTRAN_G_FUNCTION_M32NDDYDY.DAT' )  
   
      write( 100, 1409, ADVANCE='NO' )  
      write( 101, 1409, ADVANCE='NO' )  
      write( 102, 1409, ADVANCE='NO' )  
      write( 103, 1409, ADVANCE='NO' )  
      write( 104, 1409, ADVANCE='NO' )  
      write( 105, 1409, ADVANCE='NO' )  
               
      write( 200, 1409, ADVANCE='NO' )  
      write( 201, 1409, ADVANCE='NO' )  
      write( 202, 1409, ADVANCE='NO' )  
      write( 203, 1409, ADVANCE='NO' )  
      write( 204, 1409, ADVANCE='NO' )  
      write( 205, 1409, ADVANCE='NO' )  
              
      write( 300, 1409, ADVANCE='NO' )  
      write( 301, 1409, ADVANCE='NO' )  
      write( 302, 1409, ADVANCE='NO' )  
      write( 303, 1409, ADVANCE='NO' )  
      write( 304, 1409, ADVANCE='NO' )  
      write( 305, 1409, ADVANCE='NO' )  
            
              
      write( 400, 1409, ADVANCE='NO' )  
      write( 401, 1409, ADVANCE='NO' )  
      write( 402, 1409, ADVANCE='NO' )  
      write( 403, 1409, ADVANCE='NO' )  
      write( 404, 1409, ADVANCE='NO' )  
      write( 405, 1409, ADVANCE='NO' )  
  
  
  
  
 do KK = 1, NUMBER_NODE
      
      Y_INPUT = Y_MIN + ( KK - 1)*Y_STEP
      
 
        
      write( 100, 1500, ADVANCE='NO' )  Y_INPUT
      write( 101, 1500, ADVANCE='NO' )  Y_INPUT
      write( 102, 1500, ADVANCE='NO' )  Y_INPUT
      write( 103, 1500, ADVANCE='NO' )  Y_INPUT
      write( 104, 1500, ADVANCE='NO' )  Y_INPUT
      write( 105, 1500, ADVANCE='NO' )  Y_INPUT
      
      write( 200, 1500, ADVANCE='NO' )  Y_INPUT
      write( 201, 1500, ADVANCE='NO' )  Y_INPUT
      write( 202, 1500, ADVANCE='NO' )  Y_INPUT
      write( 203, 1500, ADVANCE='NO' )  Y_INPUT
      write( 204, 1500, ADVANCE='NO' )  Y_INPUT
      write( 205, 1500, ADVANCE='NO' )  Y_INPUT
      
      write( 300, 1500, ADVANCE='NO' )  Y_INPUT
      write( 301, 1500, ADVANCE='NO' )  Y_INPUT
      write( 302, 1500, ADVANCE='NO' )  Y_INPUT
      write( 303, 1500, ADVANCE='NO' )  Y_INPUT
      write( 304, 1500, ADVANCE='NO' )  Y_INPUT
      write( 305, 1500, ADVANCE='NO' )  Y_INPUT
      
      
      write( 400, 1500, ADVANCE='NO' )  Y_INPUT
      write( 401, 1500, ADVANCE='NO' )  Y_INPUT
      write( 402, 1500, ADVANCE='NO' )  Y_INPUT
      write( 403, 1500, ADVANCE='NO' )  Y_INPUT
      write( 404, 1500, ADVANCE='NO' )  Y_INPUT
      write( 405, 1500, ADVANCE='NO' )  Y_INPUT
      
 end do
 
      write( 100,* ) !------------------CHANGE LINE------------------
      write( 101,* ) !------------------CHANGE LINE------------------
      write( 102,* ) !------------------CHANGE LINE------------------
      write( 103,* ) !------------------CHANGE LINE------------------
      write( 104,* ) !------------------CHANGE LINE------------------
      write( 105,* ) !------------------CHANGE LINE------------------
                
      write( 200,* ) !------------------CHANGE LINE------------------
      write( 201,* ) !------------------CHANGE LINE------------------
      write( 202,* ) !------------------CHANGE LINE------------------
      write( 203,* ) !------------------CHANGE LINE------------------
      write( 204,* ) !------------------CHANGE LINE------------------
      write( 205,* ) !------------------CHANGE LINE------------------
                   !------------------CHANGE LINE------------------
      write( 300,* ) !------------------CHANGE LINE------------------
      write( 301,* ) !------------------CHANGE LINE------------------
      write( 302,* ) !------------------CHANGE LINE------------------
      write( 303,* ) !------------------CHANGE LINE------------------
      write( 304,* ) !------------------CHANGE LINE------------------
      write( 305,* ) !------------------CHANGE LINE------------------
                  !------------------CHANGE LINE------------------
                     !------------------CHANGE LINE------------------
      write( 400,* ) !------------------CHANGE LINE------------------
      write( 401,* ) !------------------CHANGE LINE------------------
      write( 402,* ) !------------------CHANGE LINE------------------
      write( 403,* ) !------------------CHANGE LINE------------------
      write( 404,* ) !------------------CHANGE LINE------------------
      write( 405,* ) !------------------CHANGE LINE------------------
 
  call TIME%CALCULATE_INITIAL_TIME
  
  call omp_set_num_threads(omp_get_max_threads()-1)
 
  allocate(GREEN_HV_1ST_MG(3,TOTAL_DOF_DEGREE ), GREEN_HV_2ND_MG(3,TOTAL_DOF_DEGREE ), stat = ALLOCATE_ARRAY_FLAG )
  
  if( ALLOCATE_ARRAY_FLAG /= 0)then
      write(*,*) 'ERROR IN ALLOCATING THE ARRAY'
      pause
  end if
  
!!$omp parallel do  default(none)                  &
!!$omp shared(NUMBER_NODE, X_MIN, Y_MIN, X_STEP, Y_STEP,    &
!!$omp         INFINITE_GLOBAL,     GREEN_HV_1ST_MG, GREEN_HV_2ND_MG )      &
!!$omp private(  X_INPUT, JJ, KK, LL, Y_INPUT, D_INPUT )              &
!!$omp schedule(dynamic)
  
  
  
  do JJ = 1, NUMBER_NODE
      
      X_INPUT = X_MIN + (JJ - 1)*X_STEP
       

      write( 100, 1501, ADVANCE='NO'  ) X_INPUT 
     !  write( 101, 1501, ADVANCE='NO'  ) X_INPUT 
     !  write( 102, 1501, ADVANCE='NO'  ) X_INPUT 
     !  write( 103, 1501, ADVANCE='NO'  ) X_INPUT 
     !  write( 104, 1501, ADVANCE='NO'  ) X_INPUT 
     !  write( 105, 1501, ADVANCE='NO'  ) X_INPUT 
        

        
      do KK = 1, NUMBER_NODE
       
          
       !  THREAD_ID = OMP_GET_THREAD_NUM()  
       
      !  WRITE(*,  3000 )  THREAD_ID
        
        
          Y_INPUT = Y_MIN + ( KK - 1)*Y_STEP
          
          D_INPUT = DSQRT( X_INPUT**2 + Y_INPUT**2 )
          
          LL = ( JJ - 1)*NUMBER_NODE + KK
          
   
        !   !$OMP CRITICAL        
          
           call  INFINITE_GLOBAL%CALCULATE_GF_HORIZONTAL_SEPERATE( X_INPUT, Y_INPUT, D_INPUT, GREEN_HV_1ST_MG(:,LL), GREEN_HV_2ND_MG(:,LL) ) 
    ! !$OMP END CRITICAL        
        write( 100, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_1ST_MG(1,LL) ) 
     !   write( 101, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_1ST_MG(2) ) 
     !   write( 102, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_1ST_MG(3) ) 
     !   write( 103, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_2ND_MG(1) ) 
     !   write( 104, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_2ND_MG(2) ) 
     !   write( 105, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_2ND_MG(3) )         
 
      end do
      
  
       write( 100, * )  !------------------CHANGE LINE------------------!
     !  write( 101, * )  !------------------CHANGE LINE------------------!
     !  write( 102, * )  !------------------CHANGE LINE------------------!
     !  write( 103, * )  !------------------CHANGE LINE------------------!
     !  write( 104, * )  !------------------CHANGE LINE------------------!
     !  write( 105, * )  !------------------CHANGE LINE------------------!
        
        
  end do

  !  !$omp end parallel do   
  
  
  call TIME%CALCULATE_TIME( CPU_TIME )
  
  write(2000, 2000 )  CPU_TIME
  
    DEallocate(GREEN_HV_1ST_MG, GREEN_HV_2ND_MG , stat = DEALLOCATE_ARRAY_FLAG )
  
  if( DEALLOCATE_ARRAY_FLAG /= 0)then
      write(*,*) 'ERROR IN DEALLOCATING THE ARRAY'
      pause
  end if
  
  
  
  !------------------------------------SECOND METHOD--------------------------!
    allocate(GREEN_HV_1ST_M1(3,TOTAL_DOF_DEGREE ), GREEN_HV_2ND_M1(3,TOTAL_DOF_DEGREE ), stat = ALLOCATE_ARRAY_FLAG )
  
  if( ALLOCATE_ARRAY_FLAG /= 0)then
      write(*,*) 'ERROR IN ALLOCATING THE ARRAY'
      pause
  end if
   
  
  call TIME%CALCULATE_INITIAL_TIME
  call omp_set_num_threads(omp_get_max_threads()-1)  
!!$omp parallel do collapse(2) default(none)                  &
!!$omp shared(NUMBER_NODE, X_MIN, Y_MIN, X_STEP, Y_STEP,      &
!!$omp        INFINITE_GAUSS_GLAU,      GREEN_HV_1ST_M1, GREEN_HV_2ND_M1)      &
!!$omp private(JJ, KK, LL,X_INPUT, Y_INPUT, D_INPUT  )              &
!!$omp schedule(dynamic)

   do JJ = 1, NUMBER_NODE
      
      X_INPUT = X_MIN + (JJ - 1)*X_STEP
      
     ! write( 200, 1501, ADVANCE='NO'  ) X_INPUT 
     ! write( 201, 1501, ADVANCE='NO'  ) X_INPUT 
     ! write( 202, 1501, ADVANCE='NO'  ) X_INPUT 
     ! write( 203, 1501, ADVANCE='NO'  ) X_INPUT 
     ! write( 204, 1501, ADVANCE='NO'  ) X_INPUT 
     ! write( 205, 1501, ADVANCE='NO'  ) X_INPUT 
        
       do KK = 1, NUMBER_NODE
          
          Y_INPUT = Y_MIN + ( KK - 1)*Y_STEP
          
          D_INPUT = DSQRT( X_INPUT**2 + Y_INPUT**2 )
          LL = ( JJ - 1)*NUMBER_NODE + KK
          
         call  INFINITE_GAUSS_GLAU%CALCULATE_GF_HORIZONTAL_SEPERATE( X_INPUT, Y_INPUT, D_INPUT, GREEN_HV_1ST_M1(:,LL ), GREEN_HV_2ND_M1(:,LL ) )
         
     !  write( 200, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_1ST_M1(1) ) 
     !  write( 201, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_1ST_M1(2) ) 
     !  write( 202, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_1ST_M1(3) ) 
     !  write( 203, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_2ND_M1(1) ) 
     !  write( 204, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_2ND_M1(2) ) 
     !  write( 205, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_2ND_M1(3) ) 
        
       end do
       
       
      ! write( 200, * )  !------------------CHANGE LINE------------------!
      ! write( 201, * )  !------------------CHANGE LINE------------------!
      ! write( 202, * )  !------------------CHANGE LINE------------------!
      ! write( 203, * )  !------------------CHANGE LINE------------------!
      ! write( 204, * )  !------------------CHANGE LINE------------------!
      ! write( 205, * )  !------------------CHANGE LINE------------------! 
       
       
       
   end do
   
    !!$omp end parallel do
   
     call TIME%CALCULATE_TIME( CPU_TIME )
  
  write(2000, 2001 )  CPU_TIME
   
  
     DEallocate(GREEN_HV_1ST_M1,  GREEN_HV_2ND_M1 , stat = DEALLOCATE_ARRAY_FLAG )
  
  if( DEALLOCATE_ARRAY_FLAG /= 0)then
      write(*,*) 'ERROR IN DEALLOCATING THE ARRAY'
      pause
  end if
   
      allocate(GREEN_HV_1ST_M2(3,TOTAL_DOF_DEGREE ), GREEN_HV_2ND_M2(3,TOTAL_DOF_DEGREE ), stat = ALLOCATE_ARRAY_FLAG )
  
  if( ALLOCATE_ARRAY_FLAG /= 0)then
      write(*,*) 'ERROR IN ALLOCATING THE ARRAY'
      pause
  end if
  
  
    !------------------------------------3RD METHOD--------------------------!
    call TIME%CALCULATE_INITIAL_TIME
    call omp_set_num_threads(omp_get_max_threads()-1)
!!$omp parallel do  default(none)                  &
!!$omp shared(NUMBER_NODE, X_MIN, Y_MIN, X_STEP, Y_STEP,      &
!!$omp          INFINITE_GAUSS_GLEN,    GREEN_HV_1ST_M2, GREEN_HV_2ND_M2 )      &
!!$omp private(JJ, KK, LL, X_INPUT, Y_INPUT, D_INPUT)              &
!!$omp schedule(dynamic)
      
    
    
    
    
    
   do JJ = 1, NUMBER_NODE
      
      X_INPUT = X_MIN + (JJ - 1)*X_STEP  
      
      
!      write( 300, 1501, ADVANCE='NO'  ) X_INPUT 
!      write( 301, 1501, ADVANCE='NO'  ) X_INPUT 
!      write( 302, 1501, ADVANCE='NO'  ) X_INPUT 
!      write( 303, 1501, ADVANCE='NO'  ) X_INPUT 
!      write( 304, 1501, ADVANCE='NO'  ) X_INPUT 
!      write( 305, 1501, ADVANCE='NO'  ) X_INPUT   
      
       do KK = 1, NUMBER_NODE
          
          Y_INPUT = Y_MIN + ( KK - 1)*Y_STEP
          
          D_INPUT = DSQRT( X_INPUT**2 + Y_INPUT**2 )
          
    LL = ( JJ - 1)*NUMBER_NODE + KK
        
    call  INFINITE_GAUSS_GLEN%CALCULATE_GF_HORIZONTAL_SEPERATE( X_INPUT, Y_INPUT, D_INPUT, GREEN_HV_1ST_M2(:,LL ), GREEN_HV_2ND_M2(:,LL ) )

        !  write( 300, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_1ST_M2(1) ) 
     !    write( 301, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_1ST_M2(2) ) 
     !   write( 302, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_1ST_M2(3) ) 
     !   write( 303, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_2ND_M2(1) ) 
     !   write( 304, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_2ND_M2(2) ) 
     !    write( 305, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_2ND_M2(3) ) 
   
        
   end do
   
   
        write( 300, * )  !------------------CHANGE LINE------------------!
        write( 301, * )  !------------------CHANGE LINE------------------!
        write( 302, * )  !------------------CHANGE LINE------------------!
        write( 303, * )  !------------------CHANGE LINE------------------!
        write( 304, * )  !------------------CHANGE LINE------------------!
        write( 305, * )  !------------------CHANGE LINE------------------!  
        
        
   end do
   
    !!$omp end parallel do
   call TIME%CALCULATE_TIME( CPU_TIME )
    write(2000, 2002 )  CPU_TIME 
   
        DEallocate(GREEN_HV_1ST_M2,  GREEN_HV_2ND_M2 , stat = DEALLOCATE_ARRAY_FLAG )
  
  if( DEALLOCATE_ARRAY_FLAG /= 0)then
      write(*,*) 'ERROR IN DEALLOCATING THE ARRAY'
      pause
  end if
     allocate(GREEN_HV_1ST_M3(3,TOTAL_DOF_DEGREE ), GREEN_HV_2ND_M3(3,TOTAL_DOF_DEGREE ), stat = ALLOCATE_ARRAY_FLAG )
  
  if( ALLOCATE_ARRAY_FLAG /= 0)then
      write(*,*) 'ERROR IN ALLOCATING THE ARRAY'
      pause
  end if  
         !------------------------------------4TH METHOD--------------------------!
    call TIME%CALCULATE_INITIAL_TIME 
      
    call omp_set_num_threads(omp_get_max_threads()-1)  
!!$omp parallel do   default(none)                  &
!!$omp shared(NUMBER_NODE, X_MIN, Y_MIN, X_STEP, Y_STEP,      &
!!$omp         INFINITE_GAUSS_GLENADAPTIVE,    GREEN_HV_1ST_M3, GREEN_HV_2ND_M3 )      &
!!$omp private(JJ, KK,  LL,X_INPUT, Y_INPUT, D_INPUT )              &
!!$omp schedule(dynamic)    
    
   do JJ = 1, NUMBER_NODE
      
      X_INPUT = X_MIN + (JJ - 1)*X_STEP  
      write( 400, 1501, ADVANCE='NO'  ) X_INPUT 
  !      write( 401, 1501, ADVANCE='NO'  ) X_INPUT 
  !      write( 402, 1501, ADVANCE='NO'  ) X_INPUT 
  !      write( 403, 1501, ADVANCE='NO'  ) X_INPUT 
  !      write( 404, 1501, ADVANCE='NO'  ) X_INPUT 
  !      write( 405, 1501, ADVANCE='NO'  ) X_INPUT 
        
        do KK = 1, NUMBER_NODE
          
          Y_INPUT = Y_MIN + ( KK - 1)*Y_STEP
          
          D_INPUT = DSQRT( X_INPUT**2 + Y_INPUT**2 )
          
         LL = ( JJ - 1)*NUMBER_NODE + KK
      ! CALL GAUSS_CHEBYSHEV2D%chebyshev2d_evaluate(     X_INPUT, Y_INPUT,  GREEN_HV_MG(1) )    
     !   write( 400, 1501, ADVANCE='NO'  ) GREEN_HV_MG(1)
          
          
            call  INFINITE_GAUSS_GLENADAPTIVE%CALCULATE_GF_HORIZONTAL_SEPERATE( X_INPUT, Y_INPUT, D_INPUT, GREEN_HV_1ST_M3(:,LL ), GREEN_HV_2ND_M3(:,LL ) )
         
     write( 400, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_1ST_M3(1,LL) ) 
   !    write( 401, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_1ST_M3(2) ) 
   !    write( 402, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_1ST_M3(3) ) 
   !    write( 403, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_2ND_M3(1) ) 
   !    write( 404, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_2ND_M3(2) ) 
   !    write( 405, 1501, ADVANCE='NO'  ) REAL( GREEN_HV_2ND_M3(3) )   
        

        end do
  
        
      write( 400, * )  !------------------CHANGE LINE------------------!
    !    write( 401, * )  !------------------CHANGE LINE------------------!
    !    write( 402, * )  !------------------CHANGE LINE------------------!
    !    write( 403, * )  !------------------CHANGE LINE------------------!
    !    write( 404, * )  !------------------CHANGE LINE------------------!
    !    write( 405, * )  !------------------CHANGE LINE------------------!  
        
        
  end do
 ! !$omp end parallel do
      call TIME%CALCULATE_TIME( CPU_TIME )
      
       write(2000, 2003 )  CPU_TIME 
       
           DEallocate(GREEN_HV_1ST_M3,  GREEN_HV_2ND_M3 , stat = DEALLOCATE_ARRAY_FLAG )
  
  if( DEALLOCATE_ARRAY_FLAG /= 0)then
      write(*,*) 'ERROR IN DEALLOCATING THE ARRAY'
      pause
  end if    
      
  
1409 format( '         X_INPUT                ' ) 
 1500 format( E30.15 , 2X )
1501  format( E30.15 , 2X )  

!2000 format( 'GLOBAL METHOD                ', E30.15 )
!2001 format( 'GAUSS FIXED-ORDER LAGUERRE METHOD                ', E30.15 )    
!2002 format( 'GAUSS FIXED-ORDER LEGENDRE METHOD                ', E30.15 )      
!2003 format( 'ADAPTIVE GAUS LEGENDRE METHOD                ', E30.15 )   
     
     
2000 format(   E30.15 )
2001 format(  E30.15 )    
2002 format(  E30.15 )      
2003 format(  E30.15 )  
     
 3000 FORMAT(  I5)        
     
    end program 
    
    
    