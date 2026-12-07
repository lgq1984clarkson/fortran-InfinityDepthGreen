!==============================================================================
!  Accuracy check of the infinite-depth Green function and ALL its derivatives
!
!  Point tested:  h = 0.001,  v = -0.001 (v <= 0),  v_tilde = -v = 0.001
!
!  Quantities checked (6):  G, G_h, G_v, G_hh, G_hv, G_vv
!     taken from CALCULATE_GF_HORIZONTAL_SEPERATE( X, Y, D, G1, G2 ) as
!        G1(1) = G      G1(2) = G_h     G1(3) = G_v
!        G2(1) = G_hh   G2(2) = G_hv    G2(3) = G_vv
!
!  References
!    EXACT    : closed-form solution, computed inside this program
!               (Struve/Bessel functions + I1, I3 integrals, Eqs. (20), (24))
!    ADAPTIVE : adaptive Gauss-Legendre, 4 nodes, tolerance 1.0d-7
!
!  Methods compared against both references
!    Fixed-order Gauss-Laguerre (flag 1), N = 30, 60, 90, 120
!    Fixed-order Gauss-Legendre (flag 2), N = 30, 60, 90, 120
!    Global polynomial approximation (INFINITE_GREEN_GLOBAL)
!
!  Sign convention used for the comparison = the Gauss-module convention:
!    * the global result is multiplied by GLOBAL_SIGN = -1
!    * the exact solution follows Eq. (13), G = -2 PV int e^{kv} J0/(k-1) dk,
!      and is multiplied by EXACT_SIGN = -1 to match the Gauss module
!
!  Inputs passed to CALCULATE_GF_HORIZONTAL_SEPERATE:
!    Gauss methods : X = h,  Y = v_tilde = -v  (positive)
!    Global method : X = h,  Y = v             (negative)
!    D = sqrt(h**2 + v**2) for both
!
!  Results are written to the screen and to GAUSS_ACCURACY_CHECK.DAT
!==============================================================================
program TEST_GREENFUNCTION_GAUSS_ACCURACY
    use INFINITE_DEPTH_GREEN_MODULE
    use INFINITE_DEPTH_GREEN_MODULE_GAUSS
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none

    !--------------------------------------------------------------------------
    ! Test settings (edit here)
    !--------------------------------------------------------------------------
    real(8), parameter :: H       = 6.3322
    real(8), parameter :: V       = -0.001d0   ! vertical coordinate, v <= 0
    real(8), parameter :: V_TILDE = -V         ! v_tilde = -v >= 0

    real(8), parameter :: TOL_ADAPTIVE       = 1.0d-7
    integer, parameter :: NUM_GAUSS_ADAPTIVE = 4      ! fixed nodes per panel

    integer, parameter :: NUM_ORDERS = 6
    integer, parameter :: GAUSS_ORDERS(NUM_ORDERS) = [ 30, 60, 90, 120, 150, 175 ]

    integer, parameter :: FLAG_LAGUERRE = 1
    integer, parameter :: FLAG_LEGENDRE = 2
    integer, parameter :: FLAG_ADAPTIVE = 3

    real(8), parameter :: GLOBAL_SIGN = -1.0d0   ! global -> Gauss convention
    real(8), parameter :: EXACT_SIGN  = -1.0d0   ! Eq.(13) -> Gauss convention

    ! The 6 quantities, in the order G1(1:3), G2(1:3)
    integer, parameter :: NCOMP = 6
    character(len=6), parameter :: COMP_NAME(NCOMP) = &
        [ character(len=6) :: 'G', 'G_h', 'G_v', 'G_hh', 'G_hv', 'G_vv' ]

    integer, parameter :: OUT_UNIT = 2100
    character(len=*), parameter :: OUT_FILE = 'GAUSS_ACCURACY_CHECK.DAT'

    ! Quadrature used for the exact solution (composite Gauss-Legendre)
    integer, parameter :: NGL  = 20      ! nodes per panel
    integer, parameter :: NPAN = 50      ! panels
    real(8), parameter :: PI   = 3.14159265358979323846264338327950d0

    !--------------------------------------------------------------------------
    real(8)    :: X, Y_GAUSS, Y_GLOBAL, D
    real(8)    :: XGL(NGL), WGL(NGL)
    complex(8) :: Z_EXACT(NCOMP), Z_REF(NCOMP), Z(NCOMP)

    X        = H
    Y_GAUSS  = V_TILDE    ! Gauss-based methods use  y = v_tilde (positive)
    Y_GLOBAL = V          ! global approximation uses y = v       (negative)
    D        = sqrt( X*X + V*V )

    call GAUSS_LEGENDRE_NODES( NGL, XGL, WGL )

    open( OUT_UNIT, file = OUT_FILE, status = 'replace', action = 'write' )

    call BOTH_WRITE( '# Accuracy check of G and its derivatives' )
    call BOTH_WRITE_REAL( '# h        = ', H )
    call BOTH_WRITE_REAL( '# v        = ', V )
    call BOTH_WRITE_REAL( '# v_tilde  = ', V_TILDE )
    call BOTH_WRITE_REAL( '# D        = ', D )
    call BOTH_WRITE_REAL( '# y passed to Gauss methods  = ', Y_GAUSS )
    call BOTH_WRITE_REAL( '# y passed to global method  = ', Y_GLOBAL )
    call BOTH_WRITE_REAL( '# Adaptive tolerance = ', TOL_ADAPTIVE )
    call BOTH_WRITE( '# Adaptive = Gauss-Legendre, 4 nodes, tol 1.0d-7' )
    call BOTH_WRITE( '# Exact    = closed form, Eqs. (20) and (24)' )
    call BOTH_WRITE( '# Everything is shown in the Gauss-module sign convention:' )
    call BOTH_WRITE( '#   global result x (-1),  exact Eq.(13) result x (-1)' )
    call BOTH_WRITE( '# G1(1:3) = G, G_h, G_v      G2(1:3) = G_hh, G_hv, G_vv' )
    call BOTH_WRITE( '# rel_adapt = |Z - Z_adaptive| / |Z_adaptive|' )
    call BOTH_WRITE( '# rel_exact = |Z - Z_exact|    / |Z_exact|' )
    call BOTH_WRITE( '# N = 0 in the Global_Poly rows (no Gauss order)' )
    call BOTH_WRITE( '#' )

    !--------------------------------------------------------------------------
    ! References: exact solution and adaptive Gauss-Legendre
    !--------------------------------------------------------------------------
    call EXACT_GREEN( H, V_TILDE, Z_EXACT )
    Z_EXACT = EXACT_SIGN * Z_EXACT

    call EVALUATE_GAUSS( FLAG_ADAPTIVE, NUM_GAUSS_ADAPTIVE, .true., Z_REF )

    call BOTH_WRITE( '# ===== Exact solution =====' )
    call WRITE_HEADER()
    call WRITE_BLOCK( 'Exact', 0, Z_EXACT )

    call BOTH_WRITE( '' )
    call BOTH_WRITE( '# ===== Adaptive Gauss-Legendre (reference) =====' )
    call WRITE_HEADER()
    call WRITE_BLOCK( 'Adaptive_GL_4', NUM_GAUSS_ADAPTIVE, Z_REF )

    !--------------------------------------------------------------------------
    ! Fixed-order Laguerre and Legendre
    !--------------------------------------------------------------------------
    call RUN_FIXED( FLAG_LAGUERRE, 'Gauss-Laguerre' )
    call RUN_FIXED( FLAG_LEGENDRE, 'Gauss-Legendre' )

    !--------------------------------------------------------------------------
    ! Global polynomial approximation
    !--------------------------------------------------------------------------
    call RUN_GLOBAL()

    close( OUT_UNIT )
    write(*,'(/,A,A)') 'Results written to ', OUT_FILE

contains

    !==========================================================================
    ! One fixed-order method for all Gauss orders
    !==========================================================================
    subroutine RUN_FIXED( FLAG, NAME )
        integer,          intent(in) :: FLAG
        character(len=*), intent(in) :: NAME
        integer :: IO

        call BOTH_WRITE( '' )
        call BOTH_WRITE( '# ===== Fixed-order ' // NAME // ' =====' )
        call WRITE_HEADER()

        do IO = 1, NUM_ORDERS
            call EVALUATE_GAUSS( FLAG, GAUSS_ORDERS(IO), .false., Z )
            call WRITE_BLOCK( NAME, GAUSS_ORDERS(IO), Z )
        end do
    end subroutine RUN_FIXED


    !==========================================================================
    ! Global polynomial approximation
    !==========================================================================
    subroutine RUN_GLOBAL()
        class(INFINITE_GREEN_GLOBAL), allocatable :: GG
        complex(8) :: G1(3), G2(3)

        allocate( GG )
        call GG%ALLOCATE_REQUIRED_FUNCTION
        call GG%CALCULATE_GF_HORIZONTAL_SEPERATE( X, Y_GLOBAL, D, G1, G2 )
        deallocate( GG )

        Z(1:3) = GLOBAL_SIGN * G1
        Z(4:6) = GLOBAL_SIGN * G2

        call BOTH_WRITE( '' )
        call BOTH_WRITE( '# ===== Global polynomial approximation (x -1) =====' )
        call WRITE_HEADER()
        call WRITE_BLOCK( 'Global_Poly', 0, Z )
    end subroutine RUN_GLOBAL


    !==========================================================================
    ! Gauss methods: build a fresh object, evaluate the point once, free it
    !==========================================================================
    subroutine EVALUATE_GAUSS( FLAG, NSEEDS, IS_ADAPTIVE, Z_OUT )
        integer,    intent(in)  :: FLAG, NSEEDS
        logical,    intent(in)  :: IS_ADAPTIVE
        complex(8), intent(out) :: Z_OUT(NCOMP)

        class(INFINITE_GREEN_GAUSS), allocatable :: GF
        complex(8) :: G1(3), G2(3)
        integer    :: F, NS

        allocate( GF )
        F  = FLAG
        NS = NSEEDS
        call GF%ALLOCATE_REQUIRED_FUNCTION( F, NS )

        if (IS_ADAPTIVE) call SET_ADAPTIVE_TOLERANCE( GF, TOL_ADAPTIVE )

        call GF%CALCULATE_GF_HORIZONTAL_SEPERATE( X, Y_GAUSS, D, G1, G2 )
        deallocate( GF )

        Z_OUT(1:3) = G1
        Z_OUT(4:6) = G2
    end subroutine EVALUATE_GAUSS


    !==========================================================================
    ! Set the adaptive tolerance.
    ! >>> Change this line to however your INFINITE_GREEN_GAUSS type stores
    ! >>> the tolerance (component name or setter routine).
    !==========================================================================
    subroutine SET_ADAPTIVE_TOLERANCE( GF, TOL )
        class(INFINITE_GREEN_GAUSS), intent(inout) :: GF
        real(8),                     intent(in)    :: TOL
        GF%TOLERANCE = TOL
    end subroutine SET_ADAPTIVE_TOLERANCE


    !==========================================================================
    ! EXACT SOLUTION, Eq. (13) convention:  G = -2 PV int e^{kv} J0(kh)/(k-1) dk
    !   VT = v_tilde = -v >= 0,   d = sqrt(h^2 + VT^2)
    !
    !   Re G    =  pi e^{-VT} [H0(h) + Y0(h)] + I1
    !   Re G_h  =  pi e^{-VT} [2/pi - H1(h) - Y1(h)] - h I3
    !   Re G_v  = -2/d + G
    !   Re G_hh =  2 VT/d^3 + 2/d - G - G_h/h
    !   Re G_hv =  2 h /d^3 + G_h
    !   Re G_vv = -2 VT/d^3 - 2/d + G
    !
    !   I1 = 2 e^{-VT} int_0^VT e^t / (h^2+t^2)^{1/2} dt
    !   I3 = 2 e^{-VT} int_0^VT e^t / (h^2+t^2)^{3/2} dt
    !
    !   Im G_j = pi e^{-VT} f_j(k=1,h)  with f_j from the corrected Eq. (19):
    !     -2J0, +2J1, -2J0, +2(J0 - J1/h), +2J1, -2J0
    !
    !   H0, H1 = Struve functions; Y0, Y1, J0, J1 = Bessel functions
    !==========================================================================
    subroutine EXACT_GREEN( HH, VT, ZE )
        real(8),    intent(in)  :: HH, VT
        complex(8), intent(out) :: ZE(NCOMP)

        real(8) :: DD, E, SH0, SH1, I1, I3, J0H, J1H, Y0H, Y1H
        real(8) :: R(NCOMP), AI(NCOMP)

        DD  = sqrt( HH*HH + VT*VT )
        E   = exp( -VT )

        J0H = bessel_j0( HH )
        J1H = bessel_j1( HH )
        Y0H = bessel_y0( HH )
        Y1H = bessel_y1( HH )

        ! Struve:  H0 = 2/pi   int_0^{pi/2} sin(h cos t) dt
        !          H1 = 2h/pi  int_0^{pi/2} sin(h cos t) sin^2 t dt
        SH0 = 2.0d0      / PI * GL_INTEGRAL( 1, 0.0d0, 0.5d0*PI, HH )
        SH1 = 2.0d0 * HH / PI * GL_INTEGRAL( 2, 0.0d0, 0.5d0*PI, HH )

        ! I1 with t = h sinh(s):  2 e^{-VT} int_0^{asinh(VT/h)} e^{h sinh s} ds
        ! I3 with t = h tan(s) :  2 e^{-VT}/h^2 int_0^{atan(VT/h)} e^{h tan s} cos s ds
        I1 = 2.0d0 * E           * GL_INTEGRAL( 3, 0.0d0, asinh(VT/HH), HH )
        I3 = 2.0d0 * E / (HH*HH) * GL_INTEGRAL( 4, 0.0d0, atan (VT/HH), HH )

        R(1) =  PI * E * ( SH0 + Y0H ) + I1
        R(2) =  PI * E * ( 2.0d0/PI - SH1 - Y1H ) - HH * I3
        R(3) = -2.0d0/DD + R(1)
        R(4) =  2.0d0*VT/DD**3 + 2.0d0/DD - R(1) - R(2)/HH
        R(5) =  2.0d0*HH/DD**3 + R(2)
        R(6) = -2.0d0*VT/DD**3 - 2.0d0/DD + R(1)

        AI(1) = PI * E * ( -2.0d0 * J0H )
        AI(2) = PI * E * (  2.0d0 * J1H )
        AI(3) = PI * E * ( -2.0d0 * J0H )
        AI(4) = PI * E * (  2.0d0 * ( J0H - J1H/HH ) )
        AI(5) = PI * E * (  2.0d0 * J1H )
        AI(6) = PI * E * ( -2.0d0 * J0H )

        ZE = cmplx( R, AI, kind = 8 )
    end subroutine EXACT_GREEN


    !==========================================================================
    ! Composite Gauss-Legendre integral of integrand KIND over [A, B]
    !==========================================================================
    real(8) function GL_INTEGRAL( KIND, A, B, HH )
        integer, intent(in) :: KIND
        real(8), intent(in) :: A, B, HH
        integer :: IP, IG
        real(8) :: PW, XC, T, S

        S  = 0.0d0
        PW = (B - A) / dble(NPAN)
        do IP = 1, NPAN
            XC = A + (dble(IP) - 0.5d0) * PW
            do IG = 1, NGL
                T = XC + 0.5d0 * PW * XGL(IG)
                S = S + WGL(IG) * INTEGRAND( KIND, T, HH )
            end do
        end do
        GL_INTEGRAL = 0.5d0 * PW * S
    end function GL_INTEGRAL

    real(8) function INTEGRAND( KIND, T, HH )
        integer, intent(in) :: KIND
        real(8), intent(in) :: T, HH
        select case (KIND)
        case (1);  INTEGRAND = sin( HH*cos(T) )                 ! Struve H0
        case (2);  INTEGRAND = sin( HH*cos(T) ) * sin(T)**2     ! Struve H1
        case (3);  INTEGRAND = exp( HH*sinh(T) )                ! I1
        case (4);  INTEGRAND = exp( HH*tan(T) ) * cos(T)        ! I3
        case default; INTEGRAND = 0.0d0
        end select
    end function INTEGRAND


    !==========================================================================
    ! Gauss-Legendre nodes and weights on [-1, 1] (Newton iteration)
    !==========================================================================
    subroutine GAUSS_LEGENDRE_NODES( N, XN, WN )
        integer, intent(in)  :: N
        real(8), intent(out) :: XN(N), WN(N)
        integer :: I, J, IT
        real(8) :: Z0, P1, P2, P3, DP

        do I = 1, (N + 1) / 2
            Z0 = cos( PI * (dble(I) - 0.25d0) / (dble(N) + 0.5d0) )
            do IT = 1, 100
                P1 = 1.0d0
                P2 = 0.0d0
                do J = 1, N
                    P3 = P2
                    P2 = P1
                    P1 = ( (2.0d0*J - 1.0d0) * Z0 * P2 - (J - 1.0d0) * P3 ) / dble(J)
                end do
                DP = dble(N) * ( Z0 * P1 - P2 ) / ( Z0*Z0 - 1.0d0 )
                if (abs(P1/DP) < 1.0d-16) exit
                Z0 = Z0 - P1 / DP
            end do
            XN(I)         = -Z0
            XN(N + 1 - I) =  Z0
            WN(I)         = 2.0d0 / ( (1.0d0 - Z0*Z0) * DP*DP )
            WN(N + 1 - I) = WN(I)
        end do
    end subroutine GAUSS_LEGENDRE_NODES


    !==========================================================================
    ! Output helpers
    !==========================================================================
    real(8) function REL_ERR( ZA, ZB )
        complex(8), intent(in) :: ZA, ZB
        if (abs(ZB) > 0.0d0) then
            REL_ERR = abs(ZA - ZB) / abs(ZB)
        else
            REL_ERR = abs(ZA - ZB)
        end if
    end function REL_ERR

    subroutine WRITE_HEADER()
        character(len=*), parameter :: FMT = '(A16, A6, A8, 2A26, 2A14)'
        write(*,        FMT) 'Method', 'N', 'Qty', '                 Re', &
            '                 Im', '    rel_adapt', '    rel_exact'
        write(OUT_UNIT, FMT) 'Method', 'N', 'Qty', '                 Re', &
            '                 Im', '    rel_adapt', '    rel_exact'
    end subroutine WRITE_HEADER

    subroutine WRITE_BLOCK( NAME, N, ZZ )
        character(len=*), intent(in) :: NAME
        integer,          intent(in) :: N
        complex(8),       intent(in) :: ZZ(NCOMP)
        character(len=*), parameter  :: FMT = '(A16, I6, A8, 2ES26.16, 2ES14.4)'
        integer :: C
        real(8) :: RA, RE

        do C = 1, NCOMP
            RA = REL_ERR( ZZ(C), Z_REF(C) )
            RE = REL_ERR( ZZ(C), Z_EXACT(C) )
            write(*,        FMT) NAME, N, trim(COMP_NAME(C)), &
                                 real(ZZ(C)), aimag(ZZ(C)), RA, RE
            write(OUT_UNIT, FMT) NAME, N, trim(COMP_NAME(C)), &
                                 real(ZZ(C)), aimag(ZZ(C)), RA, RE
        end do

        if (COUNT_BAD(ZZ) > 0) call BOTH_WRITE( '# WARNING: NaN/Inf in ' // NAME )
    end subroutine WRITE_BLOCK

    subroutine BOTH_WRITE( TEXT )
        character(len=*), intent(in) :: TEXT
        write(*,        '(A)') TEXT
        write(OUT_UNIT, '(A)') TEXT
    end subroutine BOTH_WRITE

    subroutine BOTH_WRITE_REAL( TEXT, R )
        character(len=*), intent(in) :: TEXT
        real(8),          intent(in) :: R
        write(*,        '(A,ES14.6)') TEXT, R
        write(OUT_UNIT, '(A,ES14.6)') TEXT, R
    end subroutine BOTH_WRITE_REAL

    integer function COUNT_BAD( ZZ )
        complex(8), intent(in) :: ZZ(NCOMP)
        integer :: C
        COUNT_BAD = 0
        do C = 1, NCOMP
            if (.not. ieee_is_finite(real(ZZ(C))) .or. &
                .not. ieee_is_finite(aimag(ZZ(C)))) COUNT_BAD = COUNT_BAD + 1
        end do
    end function COUNT_BAD

end program TEST_GREENFUNCTION_GAUSS_ACCURACY