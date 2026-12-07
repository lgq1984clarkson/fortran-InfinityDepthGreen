!==============================================================================
!  Green function on an (h, v_tilde) grid for every method, with the
!  EXACT closed-form solution as the REFERENCE.
!  Adaptive Gauss-Legendre uses TOL_ADAPTIVE = 1.0d-9 (all six quantities
!  then agree with the exact solution to ~5e-10).
!
!  Grid = same as the M2 (Newman) files:
!     h       = 0.001 ... 15,  200 points
!     v_tilde = 0.001 ... 22,  200 points
!
!  Output: matrix files in the same layout as Newman_lutaoNew.dat
!     first row    : 0, v_tilde(1), ..., v_tilde(NV)
!     other rows   : h(i), Q(i,1), ..., Q(i,NV)
!  Two files per method:  <NAME>_G.dat  and  <NAME>_Gh.dat
!     ADAPTIVE   adaptive Gauss-Legendre, 4 nodes, TOL_ADAPTIVE
!     LAGUERRE   fixed-order Gauss-Laguerre, NUM_GAUSS_REGULAR nodes
!     LEGENDRE   fixed-order Gauss-Legendre, NUM_GAUSS_REGULAR nodes
!     GLOBAL     global polynomial approximation (x GLOBAL_SIGN)
!     EXACT      closed form, Eqs. (20), (24)                  (reference)
!  Set WRITE_ALL = .true. to also write _Gv, _Ghh, _Ghv, _Gvv files.
!
!  All values: REAL part, Gauss-module sign convention.
!  Inputs to CALCULATE_GF_HORIZONTAL_SEPERATE:
!     Gauss methods: Y = v_tilde (positive);  global: Y = v = -v_tilde
!
!  Requires the corrected INFINITE_DEPTH_GREEN_MODULE_GAUSS
!  (uses THIS%TOLERANCE and the sinh-substituted adaptive integrals).
!
!  ADDITIONAL TABLES (Tables 2 and 3 of the paper), written to TABLE_POINTS.DAT
!     G and G_h at single points, absolute and relative error against EXACT:
!        Table 2:  h = 0.0010,  v_tilde = 0.0010   (grid point i = 1,  j = 1)
!        Table 3:  h = 6.3322,  v_tilde = 0.0010   (grid point i = 85, j = 1)
!     Rows: Exact, M1 global, M2 Newman (read from Newman_lutaoNew.dat and
!     Newman_lutaoNewGx.dat), M3 Gauss-Laguerre, M4 Gauss-Legendre, M5 adaptive.
!     The values are taken from the grid results, so both outputs agree.
!==============================================================================
program TEST_GREENFUNCTION_GRID
    use INFINITE_DEPTH_GREEN_MODULE
    use INFINITE_DEPTH_GREEN_MODULE_GAUSS
    use MODEL_CONSTANT_PARAMTERS, only : PROGRAM_CONSTANT
    use omp_lib
    implicit none

    !--------------------------------------------------------------------------
    ! Settings (edit here)
    !--------------------------------------------------------------------------
    integer, parameter :: NH = 200,  NV = 200
    real(8), parameter :: H_MIN  = 0.001d0, H_MAX  = 15.0d0
    real(8), parameter :: VT_MIN = 0.001d0, VT_MAX = 22.0d0

    real(8), parameter :: TOL_ADAPTIVE       = 1.0d-7    ! 1e-9 is the best choice:
                                                         ! tighter values reach round-off
                                                         ! (I3 tolerance = TOL*h^2) and only cost more
    integer, parameter :: NUM_GAUSS_ADAPTIVE = 4
    integer, parameter :: NUM_GAUSS_REGULAR  = 120

    real(8), parameter :: GLOBAL_SIGN = -1.0d0           ! global -> Gauss convention
    real(8), parameter :: EXACT_SIGN  = -1.0d0           ! Eq.(13) -> Gauss convention
    logical, parameter :: WRITE_ALL   = .false.          ! also write G_v, G_hh, G_hv, G_vv

    integer, parameter :: NMETHOD = 5, IREF = 5          ! method 5 = EXACT = reference
    character(len=8), parameter :: MNAME(NMETHOD) = &
        [ character(len=8) :: 'ADAPTIVE', 'LAGUERRE', 'LEGENDRE', 'GLOBAL', 'EXACT' ]

    integer, parameter :: NCOMP = 6
    character(len=3), parameter :: CNAME(NCOMP) = &
        [ character(len=3) :: 'G', 'Gh', 'Gv', 'Ghh', 'Ghv', 'Gvv' ]

    !--- Additional tables (edit here) --------------------------------------
    integer, parameter :: NPT = 2
    real(8), parameter :: PT_H(NPT) = [ 0.0010d0, 6.3322d0 ]   ! nearest grid point is used
    real(8), parameter :: PT_V(NPT) = [ 0.0010d0, 0.0010d0 ]
    character(len=8), parameter :: PT_TITLE(NPT) = [ character(len=8) :: 'Table 2', 'Table 3' ]

    ! Table rows: label and source (method index in RES; 0 = M2 Newman file)
    integer, parameter :: NROW = 6
    character(len=5), parameter :: ROW_LABEL(NROW) = &
        [ character(len=5) :: 'Exact', 'M1', 'M2', 'M3', 'M4', 'M5' ]
    integer, parameter :: ROW_METHOD(NROW) = [ 5, 4, 0, 2, 3, 1 ]
    !        Exact = EXACT, M1 = GLOBAL, M2 = Newman, M3 = LAGUERRE, M4 = LEGENDRE, M5 = ADAPTIVE

    character(len=*), parameter :: M2_FILE_G  = 'Newman_lutaoNew.dat'
    character(len=*), parameter :: M2_FILE_GH = 'Newman_lutaoNewGx.dat'
    character(len=*), parameter :: TABLE_FILE = 'TABLE_POINTS.DAT'

    ! Exact solution quadrature (composite Gauss-Legendre)
    integer, parameter :: NGL = 20, NPAN_I = 200, NPAN_S = 40
    real(8), parameter :: PI = 3.14159265358979323846264338327950d0

    !--------------------------------------------------------------------------
    class(INFINITE_GREEN_GLOBAL), allocatable :: GLOBAL_GF(:)
    class(INFINITE_GREEN_GAUSS),  allocatable :: GAUSS_LAG(:), GAUSS_LEG(:), GAUSS_ADP(:)

    real(8), allocatable :: RES(:,:,:,:)            ! (NH, NV, NCOMP, NMETHOD)
    real(8) :: HG(NH), VG(NV), XGL(NGL), WGL(NGL), T0
    integer :: NT, TID, I, IM, IC, IERR, F, NS

    do I = 1, NH
        HG(I) = H_MIN + (H_MAX - H_MIN) * dble(I - 1) / dble(NH - 1)
    end do
    do I = 1, NV
        VG(I) = VT_MIN + (VT_MAX - VT_MIN) * dble(I - 1) / dble(NV - 1)
    end do
    call GAUSS_LEGENDRE_NODES( NGL, XGL, WGL )

    allocate( RES(NH, NV, NCOMP, NMETHOD), stat = IERR )
    if (IERR /= 0) stop 'ERROR ALLOCATING RESULT ARRAY'

    !--------------------------------------------------------------------------
    ! One object per thread
    !--------------------------------------------------------------------------
    NT = omp_get_max_threads()
    write(*,'(A,I0,A,I0,A,I0)') 'Grid ', NH, ' x ', NV, ',  OpenMP threads = ', NT

    allocate( GLOBAL_GF(NT), GAUSS_LAG(NT), GAUSS_LEG(NT), GAUSS_ADP(NT), stat = IERR )
    if (IERR /= 0) stop 'ERROR ALLOCATING THE GREEN-FUNCTION OBJECTS'

    do TID = 1, NT
        F = 3;  NS = NUM_GAUSS_ADAPTIVE
        call GAUSS_ADP(TID)%ALLOCATE_REQUIRED_FUNCTION( F, NS )
        GAUSS_ADP(TID)%TOLERANCE = TOL_ADAPTIVE

        F = 1;  NS = NUM_GAUSS_REGULAR
        call GAUSS_LAG(TID)%ALLOCATE_REQUIRED_FUNCTION( F, NS )

        F = 2;  NS = NUM_GAUSS_REGULAR
        call GAUSS_LEG(TID)%ALLOCATE_REQUIRED_FUNCTION( F, NS )

        call GLOBAL_GF(TID)%ALLOCATE_REQUIRED_FUNCTION
    end do

    !--------------------------------------------------------------------------
    ! Evaluate and write
    !--------------------------------------------------------------------------
    do IM = 1, NMETHOD
        T0 = omp_get_wtime()
        call RUN_METHOD( IM )
        write(*,'(A,A8,A,F10.3,A)') 'Done ', MNAME(IM), '   time = ', omp_get_wtime() - T0, ' s'

        do IC = 1, NCOMP
            if (IC <= 2 .or. WRITE_ALL) call WRITE_MATRIX( IM, IC )
        end do
    end do

    !--------------------------------------------------------------------------
    ! Summary: every method against the adaptive reference
    !--------------------------------------------------------------------------
    write(*,'(/,A,ES8.1,A)') 'Max |method - EXACT| over the grid (adaptive TOL = ', TOL_ADAPTIVE, ')'
    write(*,'(A10,6A12)') 'Method', ( trim(CNAME(IC)), IC = 1, NCOMP )
    do IM = 1, NMETHOD
        if (IM == IREF) cycle
        write(*,'(A10,6ES12.3)') MNAME(IM), &
            ( maxval( abs( RES(:,:,IC,IM) - RES(:,:,IC,IREF) ) ), IC = 1, NCOMP )
    end do

    call REFERENCE_DIAGNOSTICS()

    call WRITE_POINT_TABLES()

contains

    !==========================================================================
    ! Additional tables: G and G_h at single grid points, errors vs EXACT
    !==========================================================================
    subroutine WRITE_POINT_TABLES()
        integer, parameter :: U = 3200
        character(len=1), parameter :: TB = char(9)
        real(8), allocatable :: M2G(:,:), M2GH(:,:)
        logical :: HAVE_M2
        integer :: IP, IR, IH, IV
        real(8) :: VAL(2), REFV(2), AE(2), RE(2)

        call READ_M2( HAVE_M2, M2G, M2GH )

        open( U, file = TABLE_FILE, status = 'replace', action = 'write' )

        do IP = 1, NPT
            IH = minloc( abs(HG - PT_H(IP)), dim = 1 )
            IV = minloc( abs(VG - PT_V(IP)), dim = 1 )

            REFV = RES(IH, IV, 1:2, IREF)

            write(*,'(/,A,A,F10.4,A,F10.4,A,F14.10,A,F14.10,A)') trim(PT_TITLE(IP)), &
                  ':  h = ', PT_H(IP), ',  v_tilde = ', PT_V(IP), &
                  '   (grid point h = ', HG(IH), ', v = ', VG(IV), ')'
            write(*,'(A6,2A24,4A12)') 'Method', 'G', 'G_h', &
                  'AbsErr G', 'AbsErr G_h', 'RelErr G', 'RelErr G_h'

            write(U,'(A)') ''
            write(U,'(A,A,F14.10,A,F14.10)') trim(PT_TITLE(IP)), ':  h = ', HG(IH), &
                                            ',  v_tilde = ', VG(IV)
            write(U,'(13A)') 'Method', TB, 'G', TB, 'G_h', TB, 'AbsErr_G', TB, &
                  'AbsErr_Gh', TB, 'RelErr_G', TB, 'RelErr_Gh'

            do IR = 1, NROW
                if (ROW_METHOD(IR) == 0) then                 ! M2 Newman
                    if (.not. HAVE_M2) then
                        write(*,'(A6,A)') ROW_LABEL(IR), '   (Newman files not available)'
                        write(U,'(A,A,A)') trim(ROW_LABEL(IR)), TB, 'not available'
                        cycle
                    end if
                    VAL = [ M2G(IH, IV), M2GH(IH, IV) ]
                else
                    VAL = RES(IH, IV, 1:2, ROW_METHOD(IR))
                end if

                if (ROW_METHOD(IR) == IREF) then
                    write(*,'(A6,2ES24.15,4A12)') ROW_LABEL(IR), VAL, '-', '-', '-', '-'
                    write(U,'(A,2(A,ES24.15),8A)') trim(ROW_LABEL(IR)), TB, VAL(1), TB, VAL(2), &
                          TB, '-', TB, '-', TB, '-', TB, '-'
                else
                    AE = abs( VAL - REFV )
                    RE = AE / max( abs(REFV), 1.0d-300 )
                    write(*,'(A6,2ES24.15,4ES12.3)') ROW_LABEL(IR), VAL, AE, RE
                    write(U,'(A,6(A,ES24.15))') trim(ROW_LABEL(IR)), TB, VAL(1), TB, VAL(2), &
                          TB, AE(1), TB, AE(2), TB, RE(1), TB, RE(2)
                end if
            end do
        end do

        close(U)
        write(*,'(/,A,A)') 'Tables written to ', TABLE_FILE
    end subroutine WRITE_POINT_TABLES


    !==========================================================================
    ! Read the M2 (Newman) matrix files; they must use the same grid as HG, VG
    !==========================================================================
    subroutine READ_M2( OK, QG, QGH )
        logical,              intent(out) :: OK
        real(8), allocatable, intent(out) :: QG(:,:), QGH(:,:)
        logical :: E1, E2

        inquire( file = M2_FILE_G,  exist = E1 )
        inquire( file = M2_FILE_GH, exist = E2 )
        OK = E1 .and. E2
        if (.not. OK) then
            write(*,'(/,A)') 'WARNING: Newman files not found - M2 rows will be empty'
            return
        end if

        allocate( QG(NH, NV), QGH(NH, NV) )
        call READ_ONE_MATRIX( M2_FILE_G,  QG,  OK )
        if (OK) call READ_ONE_MATRIX( M2_FILE_GH, QGH, OK )
    end subroutine READ_M2

    subroutine READ_ONE_MATRIX( FNAME, Q, OK )
        character(len=*), intent(in)    :: FNAME
        real(8),          intent(out)   :: Q(NH, NV)
        logical,          intent(inout) :: OK
        integer, parameter :: U = 3300
        real(8) :: ROW(0:NV)
        integer :: K

        open( U, file = FNAME, status = 'old', action = 'read' )
        read(U, *) ROW                                   ! 0, v(1..NV)
        if ( maxval( abs(ROW(1:NV) - VG) ) > 1.0d-5 ) then
            write(*,'(A,A)') 'WARNING: v grid differs in ', FNAME
            OK = .false.
        end if
        do K = 1, NH
            read(U, *) ROW                               ! h(k), Q(k, 1..NV)
            if ( abs(ROW(0) - HG(K)) > 1.0d-5 ) then
                write(*,'(A,A)') 'WARNING: h grid differs in ', FNAME
                OK = .false.
            end if
            Q(K, :) = ROW(1:NV)
        end do
        close(U)
    end subroutine READ_ONE_MATRIX

    !==========================================================================
    ! Where is the reference (adaptive) error, and where does it come from?
    !==========================================================================
    subroutine REFERENCE_DIAGNOSTICS()
        integer :: K, LOC(2), JH
        real(8) :: E(NH, NV), R(NH, NV), YS0, YS1, SS0, SS1, REF
        real(8) :: EMAX(4), HW(4), STR

        write(*,'(/,A)') '===== Adaptive Gauss-Legendre vs EXACT ====='
        write(*,'(A6,A12,A10,A10,A14)') 'Qty', 'max abs', 'at h', 'at v', 'max rel'
        do K = 1, NCOMP
            E = abs( RES(:,:,K,1) - RES(:,:,K,IREF) )
            R = E / max( abs(RES(:,:,K,5)), 1.0d-300 )
            LOC = maxloc(E)
            write(*,'(A6,ES12.3,2F10.4,ES14.3)') trim(CNAME(K)), E(LOC(1),LOC(2)), &
                  HG(LOC(1)), VG(LOC(2)), maxval(R)
        end do

        write(*,'(/,A)') '===== Constants used by the Gauss module ====='
        write(*,'(A,ES24.16)') 'PROGRAM_CONSTANT%PI_CONSTANT - pi    = ', &
              PROGRAM_CONSTANT%PI_CONSTANT - PI
        write(*,'(A,ES24.16)') 'PROGRAM_CONSTANT%GLOBAL_TOLERANCE    = ', &
              PROGRAM_CONSTANT%GLOBAL_TOLERANCE

        ! Special functions of the module against Fortran intrinsics / Struve integral
        EMAX = 0.0d0;  HW = 0.0d0
        do JH = 1, NH
            call GAUSS_ADP(1)%SPECIAL_FUNCTION%BesselY0( HG(JH), YS0 )
            call GAUSS_ADP(1)%SPECIAL_FUNCTION%BesselY1( HG(JH), YS1 )
            call GAUSS_ADP(1)%SPECIAL_FUNCTION%StruveH0( HG(JH), SS0 )
            call GAUSS_ADP(1)%SPECIAL_FUNCTION%StruveH1( HG(JH), SS1 )

            REF = bessel_y0( HG(JH) )
            if (abs(YS0 - REF) > EMAX(1)) then; EMAX(1) = abs(YS0 - REF); HW(1) = HG(JH); end if
            REF = bessel_y1( HG(JH) )
            if (abs(YS1 - REF) > EMAX(2)) then; EMAX(2) = abs(YS1 - REF); HW(2) = HG(JH); end if
            STR = 2.0d0 / PI * GL_INTEGRAL( 1, 0.0d0, 0.5d0*PI, HG(JH), 0.0d0, NPAN_S )
            if (abs(SS0 - STR) > EMAX(3)) then; EMAX(3) = abs(SS0 - STR); HW(3) = HG(JH); end if
            STR = 2.0d0 * HG(JH) / PI * GL_INTEGRAL( 2, 0.0d0, 0.5d0*PI, HG(JH), 0.0d0, NPAN_S )
            if (abs(SS1 - STR) > EMAX(4)) then; EMAX(4) = abs(SS1 - STR); HW(4) = HG(JH); end if
        end do
        write(*,'(/,A)') '===== SPECIAL_FUNCTION module vs double-precision reference ====='
        write(*,'(A,ES12.3,A,F9.4)') 'BesselY0  max abs err = ', EMAX(1), '  at h = ', HW(1)
        write(*,'(A,ES12.3,A,F9.4)') 'BesselY1  max abs err = ', EMAX(2), '  at h = ', HW(2)
        write(*,'(A,ES12.3,A,F9.4)') 'StruveH0  max abs err = ', EMAX(3), '  at h = ', HW(3)
        write(*,'(A,ES12.3,A,F9.4)') 'StruveH1  max abs err = ', EMAX(4), '  at h = ', HW(4)
        write(*,'(A)') '(G error ~ pi*e^{-v}*err(H0+Y0),  G_h error ~ pi*e^{-v}*err(H1+Y1))'
    end subroutine REFERENCE_DIAGNOSTICS

    !==========================================================================
    subroutine RUN_METHOD( IMETHOD )
        integer, intent(in) :: IMETHOD
        integer    :: JH, JV, ITH
        real(8)    :: H, VT, D, ZE(NCOMP)
        complex(8) :: G1(3), G2(3)

!$omp parallel do default(shared) schedule(dynamic) &
!$omp private(JH, JV, ITH, H, VT, D, G1, G2, ZE)
        do JH = 1, NH
            ITH = omp_get_thread_num() + 1
            H   = HG(JH)
            do JV = 1, NV
                VT = VG(JV)
                D  = sqrt( H*H + VT*VT )

                select case (IMETHOD)
                case (1)
                    call GAUSS_ADP(ITH)%CALCULATE_GF_HORIZONTAL_SEPERATE( H, VT, D, G1, G2 )
                    ZE(1:3) = real( G1, kind = 8 );  ZE(4:6) = real( G2, kind = 8 )
                case (2)
                    call GAUSS_LAG(ITH)%CALCULATE_GF_HORIZONTAL_SEPERATE( H, VT, D, G1, G2 )
                    ZE(1:3) = real( G1, kind = 8 );  ZE(4:6) = real( G2, kind = 8 )
                case (3)
                    call GAUSS_LEG(ITH)%CALCULATE_GF_HORIZONTAL_SEPERATE( H, VT, D, G1, G2 )
                    ZE(1:3) = real( G1, kind = 8 );  ZE(4:6) = real( G2, kind = 8 )
                case (4)
                    call GLOBAL_GF(ITH)%CALCULATE_GF_HORIZONTAL_SEPERATE( H, -VT, D, G1, G2 )
                    ZE(1:3) = GLOBAL_SIGN * real( G1, kind = 8 )
                    ZE(4:6) = GLOBAL_SIGN * real( G2, kind = 8 )
                case (5)
                    call EXACT_GREEN_REAL( H, VT, ZE )
                    ZE = EXACT_SIGN * ZE
                end select

                RES(JH, JV, :, IMETHOD) = ZE
            end do
        end do
!$omp end parallel do
    end subroutine RUN_METHOD


    !==========================================================================
    ! Matrix layout of Newman_lutaoNew.dat
    !==========================================================================
    subroutine WRITE_MATRIX( IMETHOD, ICOMP )
        integer, intent(in) :: IMETHOD, ICOMP
        integer, parameter  :: U = 3100
        character(len=64)   :: FNAME
        integer :: JH, JV

        FNAME = trim(MNAME(IMETHOD)) // '_' // trim(CNAME(ICOMP)) // '.dat'
        open( U, file = trim(FNAME), status = 'replace', action = 'write', recl = 40000 )

        write(U,'(ES24.15)', advance = 'no') 0.0d0
        do JV = 1, NV
            write(U,'(ES24.15)', advance = 'no') VG(JV)
        end do
        write(U,*)

        do JH = 1, NH
            write(U,'(ES24.15)', advance = 'no') HG(JH)
            do JV = 1, NV
                write(U,'(ES24.15)', advance = 'no') RES(JH, JV, ICOMP, IMETHOD)
            end do
            write(U,*)
        end do
        close(U)
    end subroutine WRITE_MATRIX


    !==========================================================================
    ! EXACT SOLUTION (real parts), Eq. (13) convention, VT = v_tilde > 0
    !   G    =  pi e^{-VT} [H0 + Y0] + I1
    !   G_h  =  pi e^{-VT} [2/pi - H1 - Y1] - h I3
    !   G_v  = -2/d + G
    !   G_hh =  2 VT/d^3 + 2/d - G - G_h/h
    !   G_hv =  2 h /d^3 + G_h
    !   G_vv = -2 VT/d^3 - 2/d + G
    ! I1, I3 with t = h sinh(s):
    !   I1 = 2     int_0^{asinh(VT/h)} e^{h sinh s - VT} ds
    !   I3 = 2/h^2 int_0^{asinh(VT/h)} e^{h sinh s - VT} / cosh^2 s ds
    !==========================================================================
    subroutine EXACT_GREEN_REAL( HH, VT, R )
        real(8), intent(in)  :: HH, VT
        real(8), intent(out) :: R(NCOMP)
        real(8) :: DD, E, SH0, SH1, I1, I3, S_UP

        DD   = sqrt( HH*HH + VT*VT )
        E    = exp( -VT )
        S_UP = asinh( VT / HH )

        SH0 = 2.0d0      / PI * GL_INTEGRAL( 1, 0.0d0, 0.5d0*PI, HH, VT, NPAN_S )
        SH1 = 2.0d0 * HH / PI * GL_INTEGRAL( 2, 0.0d0, 0.5d0*PI, HH, VT, NPAN_S )
        I1  = 2.0d0           * GL_INTEGRAL( 3, 0.0d0, S_UP,     HH, VT, NPAN_I )
        I3  = 2.0d0 / (HH*HH) * GL_INTEGRAL( 4, 0.0d0, S_UP,     HH, VT, NPAN_I )

        R(1) =  PI * E * ( SH0 + bessel_y0(HH) ) + I1
        R(2) =  PI * E * ( 2.0d0/PI - SH1 - bessel_y1(HH) ) - HH * I3
        R(3) = -2.0d0/DD + R(1)
        R(4) =  2.0d0*VT/DD**3 + 2.0d0/DD - R(1) - R(2)/HH
        R(5) =  2.0d0*HH/DD**3 + R(2)
        R(6) = -2.0d0*VT/DD**3 - 2.0d0/DD + R(1)
    end subroutine EXACT_GREEN_REAL

    real(8) function GL_INTEGRAL( KIND, A, B, HH, VT, NPAN )
        integer, intent(in) :: KIND, NPAN
        real(8), intent(in) :: A, B, HH, VT
        integer :: IP, IG
        real(8) :: PW, XC, T, S

        S  = 0.0d0
        PW = (B - A) / dble(NPAN)
        do IP = 1, NPAN
            XC = A + (dble(IP) - 0.5d0) * PW
            do IG = 1, NGL
                T = XC + 0.5d0 * PW * XGL(IG)
                S = S + WGL(IG) * INTEGRAND( KIND, T, HH, VT )
            end do
        end do
        GL_INTEGRAL = 0.5d0 * PW * S
    end function GL_INTEGRAL

    real(8) function INTEGRAND( KIND, T, HH, VT )
        integer, intent(in) :: KIND
        real(8), intent(in) :: T, HH, VT
        select case (KIND)
        case (1);  INTEGRAND = sin( HH*cos(T) )                         ! Struve H0
        case (2);  INTEGRAND = sin( HH*cos(T) ) * sin(T)**2             ! Struve H1
        case (3);  INTEGRAND = exp( HH*sinh(T) - VT )                   ! I1
        case (4);  INTEGRAND = exp( HH*sinh(T) - VT ) / cosh(T)**2      ! I3
        case default; INTEGRAND = 0.0d0
        end select
    end function INTEGRAND

    subroutine GAUSS_LEGENDRE_NODES( N, XN, WN )
        integer, intent(in)  :: N
        real(8), intent(out) :: XN(N), WN(N)
        integer :: K, J, IT
        real(8) :: Z0, P1, P2, P3, DP

        do K = 1, (N + 1) / 2
            Z0 = cos( PI * (dble(K) - 0.25d0) / (dble(N) + 0.5d0) )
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
            XN(K)         = -Z0
            XN(N + 1 - K) =  Z0
            WN(K)         = 2.0d0 / ( (1.0d0 - Z0*Z0) * DP*DP )
            WN(N + 1 - K) = WN(K)
        end do
    end subroutine GAUSS_LEGENDRE_NODES

end program TEST_GREENFUNCTION_GRID