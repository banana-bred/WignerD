! ================================================================================================================================ !
module wignerd
  !! Module for computing the Wigner D-matrix and d-matrix (big D and little d; Fortran is case insensitive).
  !! The d-matrix can be calculated via the analytic expression, but this can overflow for large j due to
  !! the ratios of large factoials. The d-matrix can instead be calculated via sparse banded matrix
  !! diagonalization. See DOI: 10.1103PhysRevE.92.043307 for more details.

  implicit none

  private

  public :: wigner_d
  public :: wigner_big_D
  public :: wigner_little_d

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  interface wigner_d
    !! Interface to access the routines to calculate the matrix D(α,β,γ) or d(β)
    !! based on the number of arguments
    module procedure :: wigner_big_D_jint
    module procedure :: wigner_big_D_jreal
    module procedure :: wigner_little_d_jint
    module procedure :: wigner_little_d_jreal
  end interface wigner_d

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  interface wigner_big_D
    !! Interface to access the routines to calculate D(α,β,γ) via matrix diagonalization
    !! or the analytic expression
    module procedure :: wigner_big_D_jint
    module procedure :: wigner_big_D_jreal
  end interface wigner_big_D

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  interface wigner_little_d
    !! Interface to access the routines to calculate d(β) via matrix diagonalization
    !! or the analytic expression
    module procedure :: wigner_little_d_jint
    module procedure :: wigner_little_d_jreal
  end interface wigner_little_d

! ================================================================================================================================ !
contains
! ================================================================================================================================ !

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  module function wigner_big_D_jint(j, euler_alpha, euler_beta, euler_gamma, use_analytic) result(D)
    !! Return the wigner D-matrix \(D^j_{m',m}(\alpha, \beta, \gamma)\) for integer j

    use wignerd__types,     only: rp
    use wignerd__constants, only: im

    implicit none

    integer,  intent(in) :: j
      !! The angular momentum \(j\)
    real(rp), intent(in) :: euler_alpha
      !! The Euler angle α
    real(rp), intent(in) :: euler_beta
      !! The Euler angle β
    real(rp), intent(in) :: euler_gamma
      !! The Euler angle γ
    logical,  intent(in), optional :: use_analytic
      !! Force the use of the analytic expression to obtain \(d^j(\beta)\) ?
    complex(rp), allocatable :: D(:,:)
      !! The Wigner D-matrix \(D^j(\alpha,\beta,\gamma)\)

    logical :: use_analytic_local

    use_analytic_local = .false. ; if(present(use_analytic)) use_analytic_local = use_analytic

    D = wigner_big_D_jreal(real(j, kind = rp), euler_alpha, euler_beta, euler_gamma, use_analytic_local)

  end function wigner_big_D_jint
  ! ------------------------------------------------------------------------------------------------------------------------------ !
  module function wigner_big_D_jreal(j, euler_alpha, euler_beta, euler_gamma, use_analytic) result(D)
    !! Return the wigner D-matrix \(D^j_{m',m}(\alpha, \beta, \gamma)\) for real j

    use wignerd__types,     only: rp
    use wignerd__constants, only: im

    implicit none

    real(rp), intent(in)  :: j
      !! The angular momentum \(j\)
    real(rp), intent(in) :: euler_alpha
      !! The Euler angle α
    real(rp), intent(in) :: euler_beta
      !! The Euler angle β
    real(rp), intent(in) :: euler_gamma
      !! The Euler angle γ
    logical,  intent(in), optional :: use_analytic
      !! Force the use of the analytic expression to obtain \(d^j(\beta)\) ?
    complex(rp), allocatable :: D(:,:)
      !! The Wigner D-matrix \(D^j(\alpha,\beta,\gamma)\)

    integer :: n
    integer :: i, k
    real(rp) :: mp
    real(rp),    allocatable :: little_d(:,:)
    complex(rp), allocatable :: phase_alpha(:), phase_gamma(:)

    n = nint(2*j) + 1

    ! -- allocate D
    little_d = wigner_little_d_jreal(j, euler_beta, use_analytic)

    ! -- precompute phases
    allocate(phase_alpha(n), phase_gamma(n))
    do concurrent (i = 1 : n)
      mp = -j + i - 1
      phase_alpha(i) = exp(-im * mp * euler_alpha)
      phase_gamma(i) = exp(-im * mp * euler_gamma)
    enddo

    allocate(D(n,n))
    do concurrent (i = 1 : n, k = 1 : n)
      D(i, k) = phase_alpha(i) * little_d(i, k) * phase_gamma(k)
    enddo

  end function wigner_big_D_jreal

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  module function wigner_little_d_jint(j, euler_beta, use_analytic) result(d)
    !! Return the Wigner d-matrix \(d^j_{m'm}(\beta)\) for integer j

    use wignerd__types, only: rp

    implicit none

    integer, intent(in) :: j
      !! The angular momentum \(j\)
    real(rp), intent(in) :: euler_beta
      !! The euler angle β
    logical, intent(in), optional :: use_analytic
      !! Force the use of the analytic expression to obtain \(d^j(\beta)\) ?
    real(rp), allocatable :: d(:,:)
      !! The matrix \(d^j(\beta)\)

    logical :: use_analytic_Local

    use_analytic_local = .false. ; if(present(use_analytic)) use_analytic_local = use_analytic

    d = wigner_little_d_jreal(real(j, kind = rp), euler_beta, use_analytic_local)

  end function wigner_little_d_jint
  ! ------------------------------------------------------------------------------------------------------------------------------ !
  module function wigner_little_d_jreal(j, euler_beta, use_analytic) result(d)
    !! Return the Wigner d-matrix \(d^j_{m'm}(\beta)\) for real j

    use wignerd__types,     only: rp
    use wignerd__constants, only: one

    implicit none

    real(rp), intent(in) :: j
      !! The angular momentum \(j\)
    real(rp), intent(in) :: euler_beta
      !! The euler angle β
    logical, intent(in), optional :: use_analytic
      !! Force the use of the analytic expression to obtain \(d^j(\beta)\) ?
    real(rp), allocatable :: d(:,:)
      !! The matrix \(d^j(\beta)\)

    logical :: use_analytic_local

    use_analytic_local = .false. ; if(present(use_analytic)) use_analytic_local = use_analytic

    if(use_analytic_local .eqv. .true.) then
      ! -- use the analytic expression
      d = wigner_little_d_analytic(j, euler_beta)
      return
    endif

    ! -- use the matrix diagonalization
    d = wigner_little_d_diag(j, euler_beta)

  end function wigner_little_d_jreal

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  module function wigner_little_d_analytic(j, euler_beta) result(little_d)
    !! Return the Wigner d-matrix \(d^j_{m',m}(\beta)\) via the analytic expression for real \(j\)
    use wignerd__types,     only: rp
    use wignerd__system,    only: die
    use wignerd__constants, only: zero, one, two
    use wignerd__functions, only: logfact => log_factorial

    implicit none

    real(rp), intent(in) :: j
      !! The angular momentum \(j\)
    real(rp), intent(in) :: euler_beta
      !! The euler angle β
    real(rp), allocatable :: little_d(:,:)
      !! The matrix \(d^j(\beta)\)

    integer :: i, k
    integer :: n
    integer :: two_s
    integer :: pcos, psin
    integer :: sgn

    real(rp) :: d
    real(rp) :: m, mp
    real(rp) :: s
    real(rp) :: smin, smax
    real(rp) :: cb, sb
    real(rp) :: log_abs_cb, log_abs_sb
    real(rp) :: log_prefactor, log_denom

    if(nint(2*j) .lt. 0) call die("The angular momentum j cannot be negative")
    if(abs(2*j - nint(2*j)) .gt. sqrt(epsilon(one))) &
      call die("The angular momentum j must be an integer or a half-integer")

    n = nint(2*j) + 1

    cb = cos(euler_beta / 2.0_rp)
    sb = sin(euler_beta / 2.0_rp)
    log_abs_cb = zero ; if(cb .ne. zero) log_abs_cb = log(abs(cb))
    log_abs_sb = zero ; if(sb .ne. zero) log_abs_sb = log(abs(sb))

    allocate(little_d(n, n))

    do concurrent(i = 1 : n, k = 1 : n)

      mp = -j + i - 1
      m  = -j + k - 1

      smin = max(zero, m - mp)
      smax = min(j + m, j - mp)

      log_prefactor = ( logfact(j + mp) + logfact(j - mp) + logfact(j + m) + logfact(j - m) ) / two

      d = 0
      do  two_s = nint(2*smin), nint(2*smax), 2
        s = two_s / two
        ! -- these exponents are guaranteed to be nonnegative integers, so we can
        !    use nint() because negative REALs to the power of negative REALs is illegal
        pcos = nint(2*j + m - mp - 2*s)
        psin = nint(mp - m + 2*s)

        if( (cb .eq. zero .AND. pcos .gt. 0) .OR. (sb .eq. zero .AND. psin .gt. 0) ) cycle

        ! -- sign of (-1)^(m'-m+s) * cos(β/2)^pcos * sin(β/2)^psin
        sgn = 1 - 2 * modulo(nint(mp - m + s), 2)

        if(cb .lt. zero .AND. mod(pcos, 2) .eq. 1) sgn = -sgn
        if(sb .lt. zero .AND. mod(psin, 2) .eq. 1) sgn = -sgn

        log_denom = logfact(j + m - s) + logfact(s) + logfact(mp - m + s) + logfact(j - mp - s)

        d = d + sgn * exp( log_prefactor - log_denom + pcos * log_abs_cb + psin * log_abs_sb )
      enddo

      little_d(i, k) = d

    enddo

  end function wigner_little_d_analytic

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  module function wigner_little_d_diag(j, euler_beta) result(little_d)
    !! Return the Wigner d-matrix \(d^j_{m',m}(\beta)\) via matrix diagonalization for real j
    !! see DOI: 10.1103PhysRevE.92.043307 for more details

    use wignerd__types,      only: rp
    use wignerd__system,     only: die
    use wignerd__constants,  only: zero
    use wignerd__characters, only: int2char

    implicit none

    real(rp), intent(in) :: j
      !! The angular momentum \(j\)
    real(rp), intent(in) :: euler_beta
      !! The Euler angle β
    real(rp), allocatable :: little_d(:,:)
      !! The matrix \(d^j(\beta)\)

    integer :: n

    real(rp),    allocatable :: eigvals(:)
    complex(rp), allocatable :: eigvecs(:,:)

    if(nint(2*j) .lt. 0) call die("The angular momentum j cannot be negative")
    if(abs(2*j - nint(2*j)) .gt. sqrt(epsilon(1.0_rp))) &
      call die("The angular momentum j must be an integer or a half-integer")

    n = nint(2*j) + 1

    ! -- diagonalize the Jy matrix
    diag: block

      use wignerd__characters,             only: int2char
! #ifdef USE_EXTERNAL_LAPACK
      use wignerd__lapack_interface, only: zhbev
! #else
!       use stdlib_linalg_lapack, only: zhbev => stdlib_zhbev
! #endif

      integer :: k
      integer :: kd
      integer :: ldab, ldz
      integer :: info
      integer :: nrwork
      real(rp) :: mcol
      real(rp), allocatable :: rwork(:)
      complex(rp), allocatable :: work(:)
      complex(rp), allocatable :: AB(:,:)
      character :: jobz, uplo

      jobz   = "V" ! -- get eigenvectors too
      uplo   = "U" ! -- store upper triangle of Jy
      kd     = 1   ! -- one superdiagonal
      ldab   = kd + 1
      ldz    = n
      nrwork = max(1, 3*n - 2)

      allocate(eigvals(n))
      allocate(work(n))
      allocate(rwork(nrwork))
      allocate(eigvecs(ldz, n))
      allocate(AB(ldab, n))

      ! -- build the band storage of Jy directly. Jy is tridiagonal with a zero
      !    diagonal, so only its superdiagonal <j,m-1|Jy|j,m> is needed.
      !    AB(1, k) <- Jy(k-1, k) and AB(2, k) <- 0 (diagonal).
      !    The projections m for the columns run from -j to j in unit steps.
      AB = zero
      do k = 2, n
        mcol = -j + (k - 1)
        AB(1, k) = Jy_element(j, mcol - 1, mcol)
      enddo

      call zhbev(jobz, uplo, n, kd, AB, ldab, eigvals, eigvecs, ldz, work, rwork, info)

      if(info .ne. 0) call die("Procedure ZHBEV returned with INFO = " // int2char(info))

    end block diag

    build_little_d: block

      use wignerd__lapack_interface, only: zgemm

      integer :: k
      complex(rp), allocatable :: phased(:,:), dz(:,:)

      allocate(little_d(n, n))
      allocate(phased(n, n), dz(n, n))

      ! -- with Jy = V diag(μ) V^H, the rotation is d(β) = exp(-iβJy) = V diag(e^{-iμβ}) V^H,
      !    which is real. In this case we just scale each eigenvector column by its phase once,
      !    then form the product
      do concurrent (k = 1 : n)
        phased(:, k) = eigvecs(:, k) * exp( cmplx(zero, -eigvals(k) * euler_beta, kind = rp) )
      enddo

      call zgemm("N", "C", n, n, n, (1.0_rp, 0.0_rp), phased, n, eigvecs, n, (0.0_rp, 0.0_rp), dz, n)

      little_d = dz % re

    end block build_little_d

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  contains
  ! ------------------------------------------------------------------------------------------------------------------------------ !

    ! -- !
    pure elemental function Jy_element(j, m, n) result(output)
      !! Returns the matrix element \(<jm'|J_y|jm>\) from the above reference:
      !!   $$<jm | J_y | jn> = [ X_{-n} δ_{m,n+1} - X_{n}δ_{m,n-1} ] / (2i)$$
      !! where \(X_m = sqrt( (j+m)(j-m+1) )\)

      use wignerd__types,     only: rp
      use wignerd__functions, only: delta
      use wignerd__constants, only: im, zero

      implicit none

      real(rp), intent(in) :: j
        !! The angular momentum \(j\)
      real(rp), intent(in) :: m, n
        !! The projections of \(j\)

      integer :: double_m, double_n
        !! for passing integer arguments to delta() in case of half integer projections
      complex(rp) :: output

      double_m = nint(2*m)
      double_n = nint(2*n)
      output = ( X(j, -n) * delta(double_m, double_n + 2) - X(j,n) * delta(double_m, double_n - 2) ) / (2 * im)

    end function Jy_element

    ! -- !
    pure elemental function X(j, m) result(output)
      !! Returns the quantity \(X_m = sqrt( (j + m) (j - m + 1) )\)

      implicit none

      real(rp), intent(in) :: j, m
      real(rp) :: output

      output = sqrt( (j + m) * (j - m + 1) )

    end function X

  end function wigner_little_d_diag

! ================================================================================================================================ !
end module wignerd
! ================================================================================================================================ !
