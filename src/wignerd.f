! ================================================================================================================================ !
module wignerd
  !! Module for computing the Wigner D-matrix and d-matrix (big D and little d; Fortran is case insensitive).
  !! The d-matrix can be calculated via the analytic expression, but this can overflow for large j due to
  !! the ratios of large factoials. The d-matrix can instead be calculated via sparse banded matrix
  !! diagonalization. See DOI: 10.1103PhysRevE.92.043307 for more details.
  !!
  !! The analytic expression is also available but quickly loses accuracy, so it's only applied up to
  !! j=ANALYTIC_JMAX, above which the diagonalization is used

  use wignerd__types, only: rp

  implicit none(type, external)

  private

  real(rp), parameter, public :: ANALYTIC_JMAX = 20.0_rp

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
      !! Force the use of the analytic expression to obtain \(d^j(\beta)\) ? Up until ANALYTIC_JMAX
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
      !! Force the use of the analytic expression to obtain \(d^j(\beta)\) ? Up until ANALYTIC_JMAX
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
      !! Force the use of the analytic expression to obtain \(d^j(\beta)\) ? Up until ANALYTIC_JMAX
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
      !! Force the use of the analytic expression to obtain \(d^j(\beta)\) ? Up until ANALYTIC_JMAX
    real(rp), allocatable :: d(:,:)
      !! The matrix \(d^j(\beta)\)

    logical :: use_analytic_local

    use_analytic_local = .false. ; if(present(use_analytic)) use_analytic_local = use_analytic

    call check_j(j)

    ! -- use the analytic expression unless j is too high
    if(use_analytic_local .AND. j .le. ANALYTIC_JMAX) then
      d = wigner_little_d_analytic(j, euler_beta)
      return
    endif

    ! -- use the matrix diagonalization
    d = wigner_little_d_diag(j, euler_beta)

  end function wigner_little_d_jreal

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine check_j(j)
    !! Stop if j is bad
    use, intrinsic :: ieee_arithmetic, only: isnan => ieee_is_nan
    use wignerd__types,  only: rp
    use wignerd__system, only: stderr, die
    real(rp), intent(in) :: j  !! The angular momentum quantum number \(j\)
    character(32) :: cj
    write(cj, '(ES20.10)') j
    if(isnan(j)) call die("The angular momentum j is NaN")
    if(j .lt. 0.0_rp) then
      write(stderr, '("J = ", ES20.10)') j
      call die("The angular momentum j cannot be negative")
    endif
    if(abs(2*j - nint(2*j)) .gt. sqrt(epsilon(1.0_rp))) then
      write(stderr, '("J: ", ES20.10)') j
      call die("The angular momentum j must be integral or half-integral")
    endif
    ! -- probably nobody will need this ever, but watch out for integer conversion of 2js and such
    if(j .gt. real(huge(1), kind=rp)/4.0_rp) then
      write(stderr, '("J: ", ES20.10)') j
      call die("The angular momentum j is too large. It will overflow the default integer type.&
        & This is either a mistake, or you should compile this with wider default integers")
    endif
  end subroutine check_j

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  module function wigner_little_d_analytic(j, euler_beta) result(little_d)
    !! Return the Wigner d-matrix \(d^j_{m',m}(\beta)\) via the analytic expression for real \(j\)
    use wignerd__types,     only: rp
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

    use wignerd__types,            only: rp
    use wignerd__system,           only: die
    use wignerd__constants,        only: zero, one
    use wignerd__characters,       only: i2c => int2char
    use wignerd__lapack_interface, only: dstevd, dgemm

    implicit none

    real(rp), intent(in) :: j
      !! The angular momentum \(j\)
    real(rp), intent(in) :: euler_beta
      !! The Euler angle β
    real(rp), allocatable :: little_d(:,:)
      !! The matrix \(d^j(\beta)\)

    integer  :: n, k, ia, ib
    integer  :: info, lwork, liwork
    real(rp) :: m, mu
    integer,  allocatable :: iwork(:)
    real(rp), allocatable :: diag(:), offdiag(:), work(:)
    real(rp), allocatable :: W(:,:), Wcossin(:,:), cossin(:,:)

    n = nint(2*j) + 1

    allocate(little_d(n,n))

    if(n .eq. 1) then
      little_d = one
      return
    endif

    lwork  = 1 + 4*n + n*n
    liwork = 3 + 5*n
    allocate(diag(n), offdiag(n-1), work(lwork), iwork(liwork))
    allocate(W(n,n), Wcossin(n,n), cossin(n,n))

    ! -- in the |jm> basis, J_y is tridiagonal, Hermitian, and purely imaginary, i.e.
    !      <m+1|J_y|m> = -i c_m = i <m|J_y|m+1>,  where c_m = sqrt( (j-m)(j+m+1) ) / 2
    !    The diagonal matrix P = i^k, k=0..2j gives a unitary transformation to the
    !    real and symmetric matrix T = P⁺ J_y P, whose only nonzero elements are on the
    !    super and subdiagonal, and are the matrix elements -c_m.
    diag = zero
    do k=1, n-1
      m = real(k-1,kind=rp) - j
      offdiag(k) = -sqrt( (j-m) * (j+m+1) ) / 2.0_rp
    enddo
    call dstevd("V", n, diag, offdiag, W, n, work, lwork, iwork, liwork, info)
    if(info .ne. 0) call die("Procedure DSTEVD returned with nonzero INFO = "//i2c(info))

    ! -- T = W μ W^T where μ is a diagonal matrix of eigenvalues μ=-j..j which we obviously
    !    know exactly, so just build W cos(μβ) and W sin(μβ) directly:
    !
    !      d(β) = exp(-iβ J_y) = P W exp(-iμβ) W^T P⁺, i.e.
    !      d_{ia,ib} = i^(a-b) [ C_{ia,ib} - i S_{ia,ib} ], with
    !         C = W cos(μβ) W^T
    !         S = W sin(μβ) W^T
    !
    !    meaning that this combination just picks out the sine or cosine
    !    matrix with the sign +1 or -1
    do k=1,n
      mu = real(k-1, kind=rp) - j
      Wcossin(:,k) = W(:,k) * ( cos(mu * euler_beta) + sin(mu * euler_beta) )
    enddo
    call dgemm("N", "T", n,n,n, one, Wcossin, n, W, n, zero, cossin, n) ! C + S = W [cos(μβ)+sin(μβ)] W^T
    do ib = 1, n
      do ia = 1, n
        if(modulo(ia - ib, 4) .lt. 2) then
          little_d(ia, ib) =  cossin(ia, ib)
        else
          little_d(ia, ib) = -cossin(ia, ib)
        endif
      enddo
    enddo

  end function wigner_little_d_diag

! ================================================================================================================================ !
end module wignerd
! ================================================================================================================================ !
