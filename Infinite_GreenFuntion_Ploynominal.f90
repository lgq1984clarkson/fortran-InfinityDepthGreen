
    module  polynominal_module
    implicit none
    
        type INFINITE_PLOY
        
        real(8),dimension(10, 4)  ::  POLYNOMINAL
        real(8),dimension(10, 3)  ::  POLYNOMINAL_DH 
        LOGICAL   ::   INITIALIZED_FLAG = .FALSE. 
        
    contains 
    procedure  ::   INITILIZE_PARAMETER
    procedure  ::   CALCUALTE_FUNCTION
  
    end type INFINITE_PLOY
    
    contains
    
    subroutine INITILIZE_PARAMETER(THIS)
    implicit none
    class(INFINITE_PLOY), intent(inout):: THIS
  
    !-----------------------PARAMETER A---------------------!
    THIS%POLYNOMINAL(1,1) =  1.210D0
    THIS%POLYNOMINAL(2,1) = -13.3280D0
    THIS%POLYNOMINAL(3,1) = 215.8960D0
    THIS%POLYNOMINAL(4,1) = -1763.960D0
    
    THIS%POLYNOMINAL(5,1) =  8418.940D0
    THIS%POLYNOMINAL(6,1) =  -24314.210D0
    THIS%POLYNOMINAL(7,1) =   42002.570D0
    THIS%POLYNOMINAL(8,1) =   -41592.90D0
    
    THIS%POLYNOMINAL(9,1) =   21859.0D0
    THIS%POLYNOMINAL(10,1) =  -4838.60D0
    
    
     !-----------------------PARAMETER B---------------------!
    THIS%POLYNOMINAL(1, 2) =  0.9380D0
    THIS%POLYNOMINAL(2, 2) = +5.3730D0
    THIS%POLYNOMINAL(3, 2) = -67.920D0
    THIS%POLYNOMINAL(4, 2) =  796.5340D0
    THIS%POLYNOMINAL(5, 2) =  -4780.770D0
    THIS%POLYNOMINAL(6, 2) =  17137.740D0
    THIS%POLYNOMINAL(7, 2) =   -36618.810D0
    THIS%POLYNOMINAL(8, 2) =   44894.060D0
    THIS%POLYNOMINAL(9, 2) =   -29030.240D0
    THIS%POLYNOMINAL(10,2) =  7671.220D0
    
        !-----------------------PARAMETER C-------------------!
    THIS%POLYNOMINAL(1, 3) =  1.2680D0
    THIS%POLYNOMINAL(2, 3) =  -9.7470D0
    THIS%POLYNOMINAL(3, 3) = 209.6530D0
    THIS%POLYNOMINAL(4, 3) =  -1397.890D0
    THIS%POLYNOMINAL(5, 3) =  5155.670D0
    THIS%POLYNOMINAL(6, 3) =  -9844.350D0
    THIS%POLYNOMINAL(7, 3) =    9136.40D0
    THIS%POLYNOMINAL(8, 3) =   -3272.620D0
    THIS%POLYNOMINAL(9, 3) =   0.0D0
    THIS%POLYNOMINAL(10,3) =  0.0D0
    
    
     !-----------------------PARAMETER D-------------------!
    THIS%POLYNOMINAL(1, 4) =  0.6320D0
    THIS%POLYNOMINAL(2, 4) =  -40.970D0
    THIS%POLYNOMINAL(3, 4) =  667.160D0
    THIS%POLYNOMINAL(4, 4) = -6072.070D0
    THIS%POLYNOMINAL(5, 4) =  31127.390D0
    THIS%POLYNOMINAL(6, 4) =  -96293.050D0
    THIS%POLYNOMINAL(7, 4) =   181856.750D0
    THIS%POLYNOMINAL(8, 4) =    -205690.430D0
    THIS%POLYNOMINAL(9, 4) =   128170.20D0
    THIS%POLYNOMINAL(10,4) =  -33744.60D0
        
    
    
    
    
        !-----------------------PARAMETER A*---------------------!
    THIS%POLYNOMINAL_DH(1,1) =  2.9480D0
    THIS%POLYNOMINAL_DH(2,1) = -24.530D0
    THIS%POLYNOMINAL_DH(3,1) = 249.690D0
    THIS%POLYNOMINAL_DH(4,1) = -754.850D0 
    THIS%POLYNOMINAL_DH(5,1) =  -1187.710D0
    THIS%POLYNOMINAL_DH(6,1) =   16370.750D0
    THIS%POLYNOMINAL_DH(7,1) =  -48811.410D0
    THIS%POLYNOMINAL_DH(8,1) =   68220.870D0
    THIS%POLYNOMINAL_DH(9,1) =   -46688.0D0
    THIS%POLYNOMINAL_DH(10,1) =  12622.250D0
    
   !-----------------------PARAMETER B*---------------------!
    THIS%POLYNOMINAL_DH(1, 2) =  1.110D0
    THIS%POLYNOMINAL_DH(2, 2) = 2.8940D0
    THIS%POLYNOMINAL_DH(3, 2) = -76.7650D0
    THIS%POLYNOMINAL_DH(4, 2) = 1565.350D0
    THIS%POLYNOMINAL_DH(5, 2) =  -11336.190D0
    THIS%POLYNOMINAL_DH(6, 2) =   44270.150D0
    THIS%POLYNOMINAL_DH(7, 2) =   -97014.110D0
    THIS%POLYNOMINAL_DH(8, 2) =    118879.260D0
    THIS%POLYNOMINAL_DH(9, 2) =    -76209.820D0
    THIS%POLYNOMINAL_DH(10,2) =   19923.280D0
    
     !-----------------------PARAMETER C*---------------------!
    THIS%POLYNOMINAL_DH(1, 3) =  14.190D0
    THIS%POLYNOMINAL_DH(2, 3) =  -148.240D0
    THIS%POLYNOMINAL_DH(3, 3) =  847.80D0
    THIS%POLYNOMINAL_DH(4, 3) =  -2318.580D0
    THIS%POLYNOMINAL_DH(5, 3) =   3168.350D0
    THIS%POLYNOMINAL_DH(6, 3) =   -1590.27D0 
    THIS%POLYNOMINAL_DH(7, 3) =  0.0D0
    THIS%POLYNOMINAL_DH(8, 3) =  0.0D0
    THIS%POLYNOMINAL_DH(9, 3) =  0.0D0
    THIS%POLYNOMINAL_DH(10,3) =   0.0D0
    
    
    THIS%INITIALIZED_FLAG = .TRUE.  
    end subroutine INITILIZE_PARAMETER
    
    
    subroutine CALCUALTE_FUNCTION(THIS, PARAMETER_ROU, RESULTS_TEMP1, RESULTS_TEMP2)
    implicit none
    class(INFINITE_PLOY), intent(inout) ::    THIS
    real(8),              intent( in )  ::    PARAMETER_ROU
    real(8), dimension(:), intent(out ) ::    RESULTS_TEMP1
    real(8), dimension(:), intent(out ) ::    RESULTS_TEMP2 
    
  !----------------------------LOCAL VARISLE-------------------!
    
    integer   ::  II, JJ,II_INPUT
    REAL(8)   ::  TEMP_VALUE
    
    RESULTS_TEMP1(:) = 0.0D0
    RESULTS_TEMP2(:) = 0.0D0
    
   IF( THIS%INITIALIZED_FLAG == .FALSE.   )THEN
       
       CALL this%INITILIZE_PARAMETER
       THIS%INITIALIZED_FLAG = .TRUE.  
       
   END IF
   
   
    do JJ = 1, 3
        
             do II = 1, 10   
                 
                 II_INPUT = II - 1
                 
                 TEMP_VALUE = PARAMETER_ROU**II_INPUT
                 
                 RESULTS_TEMP1( JJ) = RESULTS_TEMP1(JJ ) +  THIS%POLYNOMINAL(II, JJ )*TEMP_VALUE
                 RESULTS_TEMP2( JJ ) = RESULTS_TEMP2( JJ ) + THIS%POLYNOMINAL_DH(II, JJ )*TEMP_VALUE
             
             end do
    
             
             
    end do
    
        do II = 1, 10
                 
                 II_INPUT = II - 1
                 TEMP_VALUE = PARAMETER_ROU**II_INPUT       
                 RESULTS_TEMP1( 4) = RESULTS_TEMP1(4 ) +  THIS%POLYNOMINAL(II, 4 )*TEMP_VALUE
      
       end do
    
       
    end subroutine CALCUALTE_FUNCTION
    
    
    
    
    end module polynominal_module