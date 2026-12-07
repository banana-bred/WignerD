! ================================================================================================================================ !
module test_wignerd
  use wignerd,            only: wigner_d, wigner_little_d, wigner_big_D
  use testdrive,          only: new_unittest, unittest_type, error_type, check
  use wignerd__types,     only: rp
  use wignerd__constants, only: zero, one, two, three, four, pi

  implicit none(type, external)

  private

  public :: collect_wignerd

  real(rp), parameter :: atol       = 1e-14_rp !! small-j, exact-value checks
  real(rp), parameter :: atol_prop  = 1e-12_rp !! bigger j, matrix property checks
  real(rp), parameter :: atol_cross = 1e-10_rp !! cross checks between analytic and diagonalization

! ================================================================================================================================ !
contains
! ================================================================================================================================ !

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine collect_wignerd(testsuites)
    !! Collect all exported unit tests

    implicit none

    type(unittest_type), allocatable, intent(out) :: testsuites(:)
      !! collection of tests

    testsuites = [                                                                                                &
                new_unittest("d_analytic special values",                  test_little_d_special_values_analytic) &
              , new_unittest("d_diag special values",                      test_little_d_special_values_diag)     &
              , new_unittest("cross-check:   analytic vs diagonalization", test_cross_check)                      &
              , new_unittest("orthogonality: d d^T = 1",                   test_orthogonality)                    &
              , new_unittest("d(0) = 1, d(2pi) = (-1)^2j",                 test_0_2pi)                            &
              , new_unittest("symmetry relations (analytic)",              test_symmetries)                       &
              , new_unittest("symmetry relations (diagonalization)",       test_symmetries_diag)                  &
              , new_unittest("composition d(b1) d(b2) = d(b1+b2)",         test_composition)                      &
              , new_unittest("large j known d_jj, d_00, d(π)",             test_largej_known)                     &
              , new_unittest("use_analytic fallback",                      test_analytic_fallback)                &
      ]
  end subroutine collect_wignerd

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine test_cross_check(error)
    !! Check analytic vs diagonalization methods against each other

    implicit none

    type(error_type), allocatable, intent(out) :: error

    integer  :: ij, ibeta
    real(rp) :: j, beta
    real(rp), allocatable :: da(:,:), dd(:,:)

    real(rp), parameter :: j_array(4)    = [ 5.0_rp, 10.0_rp, 11.5_rp, 21.0_rp/2 ]
    real(rp), parameter :: beta_array(6) = [ 0.1_rp, 1.0_rp, pi/2, 2.5_rp, 1.2_rp*pi, 1.9_rp*pi ]

    do ij = 1, size(j_array)
      j = j_array(ij)
      do ibeta = 1, size(beta_array)
        beta = beta_array(ibeta)

        da = wigner_little_d(j, beta, use_analytic = .true.)
        dd = wigner_little_d(j, beta)

        call check(error, maxval(abs(da - dd)), zero, thr = atol_cross)
        if(allocated(error)) return

      enddo
    enddo

  end subroutine test_cross_check

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine test_orthogonality(error)
    !! Test orthognoality on d(β)

    implicit none

    type(error_type), allocatable, intent(out) :: error

    integer  :: ij
    real(rp) :: j, beta
    real(rp), allocatable :: d(:,:)

    real(rp), parameter :: j_array(4) = [ 0.5_rp, 3.0_rp, 15.0_rp/2, 12.0_rp ]

    beta = 0.7_rp

    do ij = 1, size(j_array)
      j = j_array(ij)

      d = wigner_little_d(j, beta, use_analytic = .true.)
      call check(error, ortho_error(d), zero, thr = atol_prop)
      if(allocated(error)) return

      d = wigner_little_d(j, beta)
      call check(error, ortho_error(d), zero, thr = atol_prop)
      if(allocated(error)) return

    enddo

    ! -- diag method only for large j
    d = wigner_little_d(60.0_rp, 2.3_rp)
    call check(error, ortho_error(d), zero, thr = 1e-11_rp)
    if(allocated(error)) return

  end subroutine test_orthogonality

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine test_0_2pi(error)
    !! d(0) = 1, and a 2pi rotation gives (+1) for integer j but (-1) for
    !! half-integer j: d(2pi) = (-1)^(2j) * 1. This pins down the global
    !! sign/phase convention, which the other property tests are blind to.

    implicit none

    type(error_type), allocatable, intent(out) :: error

    integer  :: ij, n, i
    real(rp) :: j, sgn
    real(rp), allocatable :: d(:,:), eye(:,:)

    real(rp), parameter :: j_array(4) = [ 0.5_rp, 1.0_rp, 5.0_rp/2, 4.0_rp ]

    do ij = 1, size(j_array)
      j   = j_array(ij)
      n   = nint(2*j) + 1
      sgn = one ; if(mod(nint(2*j), 2) .eq. 1) sgn = -one

      allocate(eye(n,n)) ; eye = zero
      do i = 1, n ; eye(i,i) = one ; enddo

      d = wigner_little_d(j, zero, use_analytic = .true.)
      call check(error, maxval(abs(d - eye)), zero, thr = atol)
      if(allocated(error)) return

      d = wigner_little_d(j, zero)
      call check(error, maxval(abs(d - eye)), zero, thr = atol)
      if(allocated(error)) return

      d = wigner_little_d(j, two*pi, use_analytic = .true.)
      call check(error, maxval(abs(d - sgn*eye)), zero, thr = atol_prop)
      if(allocated(error)) return

      d = wigner_little_d(j, two*pi)
      call check(error, maxval(abs(d - sgn*eye)), zero, thr = atol_prop)
      if(allocated(error)) return

      deallocate(eye)
    enddo

  end subroutine test_0_2pi

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine test_symmetries(error)
    !! Some d-matrix symmetries
    !!   d_{m'm}(β)  = (-1)^(m'-m) d_{mm'}(β)
    !!   d_{m'm}(β)  = d_{-m,-m'}(β)
    !!   d_{m'm}(-β) = d_{mm'}(β), i.e. d(-β) = d(β)^T

    implicit none

    type(error_type), allocatable, intent(out) :: error

    integer  :: ij, i, k, n, imk
    real(rp) :: j, beta, sgn, worst
    real(rp), allocatable :: d(:,:), dneg(:,:)

    real(rp), parameter :: j_array(3) = [ 2.0_rp, 7.0_rp/2, 6.0_rp ]

    beta = 1.1_rp

    do ij = 1, size(j_array)
      j = j_array(ij)
      n = nint(2*j) + 1

      d    = wigner_little_d(j, beta, use_analytic = .true.)
      dneg = wigner_little_d(j, -beta, use_analytic = .true.)

      worst = zero
      do i = 1, n
        do k = 1, n
          imk = i - k
          sgn = one ; if(mod(abs(imk), 2) .eq. 1) sgn = -one
          worst = max(worst, abs(d(i,k) - sgn * d(k,i)))
          worst = max(worst, abs(d(i,k) - d(n+1-k, n+1-i)))
          worst = max(worst, abs(dneg(i,k) - d(k,i)))
        enddo
      enddo

      call check(error, worst, zero, thr = atol_prop)
      if(allocated(error)) return

    enddo

  end subroutine test_symmetries

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine test_symmetries_diag(error)
    !! Symmetry test for diagonalization route too
    !!   d_{m'm}(β)  = (-1)^(m'-m) d_{mm'}(β)
    !!   d_{m'm}(β)  = d_{-m,-m'}(β)
    !!   d_{m'm}(-β) = d_{mm'}(β), i.e. d(-β) = d(β)^T

    type(error_type), allocatable, intent(out) :: error

    integer  :: ij, i, k, n
    real(rp) :: j, sgn, worst
    real(rp), allocatable :: d(:,:), dneg(:,:)

    real(rp), parameter :: beta = 1.1_rp
    real(rp), parameter :: j_array(4) = [ 2._rp, 7._rp/2._rp, 40._rp, 121._rp/2._rp ]

    do ij = 1, size(j_array)
      j = j_array(ij)
      n = nint(2*j) + 1

      d    = wigner_little_d(j,  beta)
      dneg = wigner_little_d(j, -beta)

      worst = zero
      do i = 1, n
        do k = 1, n
          sgn = one ; if(mod(abs(i - k), 2) .eq. 1) sgn = -one
          worst = max(worst, abs(d(i,k)    - sgn * d(k,i)))
          worst = max(worst, abs(d(i,k)    - d(n+1-k, n+1-i)))
          worst = max(worst, abs(dneg(i,k) - d(k,i)))
        enddo
      enddo

      call check(error, worst, zero, thr = atol_prop)
      if(allocated(error)) return

    enddo

  end subroutine test_symmetries_diag


  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine test_composition(error)
    !! Composition of same-axis rotations: d(β1) d(β2) = d(β1 + β2).

    implicit none

    type(error_type), allocatable, intent(out) :: error

    integer  :: ij
    real(rp) :: j, b1, b2
    real(rp), allocatable :: d1(:,:), d2(:,:), d12(:,:)

    real(rp), parameter :: j_array(3) = [ 1.0_rp, 5.0_rp/2, 7.0_rp ]

    b1 = 0.4_rp ; b2 = 1.7_rp

    do ij = 1, size(j_array)
      j = j_array(ij)

      d1  = wigner_little_d(j, b1, use_analytic = .true.)
      d2  = wigner_little_d(j, b2, use_analytic = .true.)
      d12 = wigner_little_d(j, b1 + b2, use_analytic = .true.)
      call check(error, maxval(abs(matmul(d1, d2) - d12)), zero, thr = atol_prop)
      if(allocated(error)) return

      d1  = wigner_little_d(j, b1)
      d2  = wigner_little_d(j, b2)
      d12 = wigner_little_d(j, b1 + b2)
      call check(error, maxval(abs(matmul(d1, d2) - d12)), zero, thr = atol_prop)
      if(allocated(error)) return

    enddo

  end subroutine test_composition

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine test_big_D(error)
    !! The big-D-matrix must be unitary, and must reduce to the little-d-matrix at α = γ = 0.
    !! Its phases must also follow D_{m'm}(α,β,γ) = e^{-i m' α} d_{m'm}(β) e^{-i m γ}

    implicit none

    type(error_type), allocatable, intent(out) :: error

    integer  :: ij, i, k, n
    real(rp) :: j, alpha, beta, gam, worst, m, mp
    real(rp), allocatable :: d(:,:)
    complex(rp), allocatable :: D_mat(:,:), U(:,:)
    complex(rp), parameter :: iim = (0.0_rp, 1.0_rp)

    real(rp), parameter :: j_array(3) = [ 1.0_rp, 3.0_rp/2, 3.0_rp ]

    alpha = 0.3_rp ; beta = 0.8_rp ; gam = 2.1_rp

    do ij = 1, size(j_array)
      j = j_array(ij)
      n = nint(2*j) + 1

      ! -- D -> d reduction
      D_mat = wigner_d(j, zero, beta, zero)
      d     = wigner_little_d(j, beta)
      call check(error, maxval(abs(D_mat - d)), zero, thr = atol)
      if(allocated(error)) return

      ! -- unitarity
      D_mat = wigner_big_D(j, alpha, beta, gam)
      U     = matmul(D_mat, conjg(transpose(D_mat)))
      worst = zero
      do i = 1, n
        do k = 1, n
          if(i .eq. k) then
            worst = max(worst, abs(U(i,k) - one))
          else
            worst = max(worst, abs(U(i,k)))
          endif
        enddo
      enddo
      call check(error, worst, zero, thr = atol_prop)
      if(allocated(error)) return

      ! -- phases
      worst = zero
      do i = 1, n
        do k = 1, n
          mp = -j + i - 1
          m  = -j + k - 1
          worst = max(worst, abs( D_mat(i,k) - exp(-iim*mp*alpha) * d_of(j, beta, i, k) * exp(-iim*m*gam) ))
        enddo
      enddo
      call check(error, worst, zero, thr = atol_prop)
      if(allocated(error)) return

    enddo

  contains

    function d_of(j, beta, i, k) result(val)
      real(rp), intent(in) :: j, beta
      integer,  intent(in) :: i, k
      real(rp) :: val
      real(rp), allocatable, save :: dcache(:,:)
      real(rp), save :: jcache = -one, bcache = -huge(one)
      if(j .ne. jcache .or. beta .ne. bcache) then
        dcache = wigner_little_d(j, beta)
        jcache = j ; bcache = beta
      endif
      val = dcache(i, k)
    end function d_of

  end subroutine test_big_D

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  pure function ortho_error(d) result(err)
    !! max element of | d d^T - 1 |
    implicit none
    real(rp), intent(in) :: d(:,:)
    real(rp) :: err
    real(rp), allocatable :: p(:,:)
    integer :: i
    p = matmul(d, transpose(d))
    do i = 1, size(p, 1) ; p(i,i) = p(i,i) - one ; enddo
    err = maxval(abs(p))
  end function ortho_error

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine test_little_d_special_values_analytic(error)
    !! Test known analytic values of $d^j_{m',m}(\beta)$ for small j using the analytic d-matrix routine

    implicit none

    type(error_type), allocatable, intent(out) :: error

    integer  :: ibeta
    real(rp) :: j
    real(rp), target :: beta_array(8)
    real(rp), allocatable :: d(:,:)
    real(rp), pointer :: beta

    ! -- the four quadrants and the four axes
    beta_array = [(pi * ibeta / four, ibeta = 0, 7 )]

    ! -- j = 0 --------------------------------------------------- !
    j    = zero
    do ibeta = 1, size(beta_array, 1)

      beta => beta_array(ibeta)

      ! -- integer j
      d = wigner_little_d(nint(j), beta, use_analytic = .true.)

      call check(error, d(1,1), one, thr = atol)
      if(allocated(error)) return

      ! -- real j
      d = wigner_little_d(j, beta, use_analytic = .true.)

      call check(error, d(1,1), one)
      if(allocated(error)) return

    enddo

    ! -- j = 1/2 ------------------------------------------------- !
    j    = one / two
    do ibeta = 1, size(beta_array, 1)

      beta => beta_array(ibeta)

      d    = wigner_little_d(j, beta, use_analytic = .true.)

      ! -- m' = 1/2, m = -1/2
      call check(error, d(2,1), -sin(beta / 2), thr = atol)
      if(allocated(error)) return
      ! -- m' = 1/2, m =  1/2
      call check(error, d(2,2), cos(beta / 2), thr = atol)
      if(allocated(error)) return

    enddo

    ! -- j = 1 --------------------------------------------------- !
    j = one
    do ibeta = 1, size(beta_array, 1)

      beta => beta_array(ibeta)

      ! -- integer j
      d    = wigner_little_d(nint(j), beta, use_analytic = .true.)

      ! -- m' = 0, m = 0
      call check(error, d(2,2), cos(beta), thr = atol)
      if(allocated(error)) return
      ! -- m' = 1, m = -1
      call check(error, d(3,1), (one - cos(beta)) / two, thr = atol)
      if(allocated(error)) return
      ! -- m' = 1, m = 0
      call check(error, d(3,2), -sin(beta) / sqrt(two), thr = atol)
      if(allocated(error)) return
      ! -- m' = 1, m = 1
      call check(error, d(3,3), (one + cos(beta)) / two, thr = atol)
      if(allocated(error)) return

      ! -- real j
      d    = wigner_little_d(j, beta, use_analytic = .true.)

      ! -- m' = 0, m = 0
      call check(error, d(2,2), cos(beta), thr = atol)
      if(allocated(error)) return
      ! -- m' = 1, m = -1
      call check(error, d(3,1), (one - cos(beta)) / two, thr = atol)
      if(allocated(error)) return
      ! -- m' = 1, m = 0
      call check(error, d(3,2), -sin(beta) / sqrt(two), thr = atol)
      if(allocated(error)) return
      ! -- m' = 1, m = 1
      call check(error, d(3,3), (one + cos(beta)) / two, thr = atol)
      if(allocated(error)) return

    enddo

    ! -- j = 3/2 ------------------------------------------------- !
    j    = three / two
    do ibeta = 1, size(beta_array, 1)

      beta => beta_array(ibeta)

      d    = wigner_little_d(j, beta, use_analytic = .true.)

      ! -- m' = 3/2, m = 3/2
      call check(error, d(4,4), cos(beta / 2) * (1 + cos(beta)) / 2, thr = atol)
      if(allocated(error)) return
      ! -- m' = 3/2, m = 1/2
      call check(error, d(4,3), -sqrt(three)/2 * (1 + cos(beta)) * sin(beta / 2), thr = atol)
      if(allocated(error)) return
      ! -- m' = 3/2, m = -1/2
      call check(error, d(4,2), sqrt(three)/2 * (1 - cos(beta)) * cos(beta / 2), thr = atol)
      if(allocated(error)) return
      ! -- m' = 3/2, m = -3/2
      call check(error, d(4,1), -(1 - cos(beta)) * sin(beta / 2) / 2, thr = atol)
      if(allocated(error)) return
      ! -- m' = 1/2, m = 1/2
      call check(error, d(3,3), (3*cos(beta) - 1) * cos(beta / 2) / 2, thr = atol)
      if(allocated(error)) return
      ! -- m' = 1/2, m = -1/2
      call check(error, d(3,2), -(3*cos(beta) + 1) * sin(beta / 2) / 2, thr = atol)
      if(allocated(error)) return

    enddo

    nullify(beta)


  end subroutine test_little_d_special_values_analytic

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine test_little_d_special_values_diag(error)
    !! Test known analytic values of $d^j_{m',m}(\beta)$ for small j using the diagonalization d-matrix routine

    type(error_type), allocatable, intent(out) :: error

    integer  :: ibeta
    real(rp) :: j
    real(rp), target :: beta_array(8)
    real(rp), allocatable :: d(:,:)
    real(rp), pointer :: beta

    ! -- the four quadrants and the four axes
    beta_array = [(pi * ibeta / four, ibeta = 0, 7 )]

    ! -- j = 0 --------------------------------------------------- !
    j = zero
    do ibeta = 1, size(beta_array, 1)

      beta => beta_array(ibeta)

      ! -- integer j
      d    = wigner_little_d(nint(j), beta)

      call check(error, d(1,1), one, thr = atol)
      if(allocated(error)) return

      ! -- real j
      d = wigner_little_d(j, beta)

      call check(error, d(1,1), one, thr = atol)
      if(allocated(error)) return

    enddo

    ! -- j = 1/2 ------------------------------------------------- !
    j    = one / two
    do ibeta = 1, size(beta_array, 1)

      beta => beta_array(ibeta)

      d    = wigner_little_d(j, beta)

      ! -- m' = 1/2, m = -1/2
      call check(error, d(2,1), -sin(beta / 2), thr = atol)
      if(allocated(error)) return
      ! -- m' = 1/2, m =  1/2
      call check(error, d(2,2), cos(beta / 2), thr = atol)
      if(allocated(error)) return

    enddo

    ! -- j = 1 --------------------------------------------------- !
    j = one
    do ibeta = 1, size(beta_array, 1)

      beta => beta_array(ibeta)

      ! -- integer j
      d    = wigner_little_d(nint(j), beta)

      ! -- m' = 0, m = 0
      call check(error, d(2,2), cos(beta), thr = atol)
      if(allocated(error)) return
      ! -- m' = 1, m = -1
      call check(error, d(3,1), (one - cos(beta)) / two, thr = atol)
      if(allocated(error)) return
      ! -- m' = 1, m = 0
      call check(error, d(3,2), -sin(beta) / sqrt(two), thr = atol)
      if(allocated(error)) return
      ! -- m' = 1, m = 1
      call check(error, d(3,3), (one + cos(beta)) / two, thr = atol)
      if(allocated(error)) return

      ! -- real j
      d    = wigner_little_d(j, beta)

      ! -- m' = 0, m = 0
      call check(error, d(2,2), cos(beta), thr = atol)
      if(allocated(error)) return
      ! -- m' = 1, m = -1
      call check(error, d(3,1), (one - cos(beta)) / two, thr = atol)
      if(allocated(error)) return
      ! -- m' = 1, m = 0
      call check(error, d(3,2), -sin(beta) / sqrt(two), thr = atol)
      if(allocated(error)) return
      ! -- m' = 1, m = 1
      call check(error, d(3,3), (one + cos(beta)) / two, thr = atol)
      if(allocated(error)) return

    enddo


    ! -- j = 3/2 ------------------------------------------------- !
    j    = three / two
    do ibeta = 1, size(beta_array, 1)

      beta => beta_array(ibeta)

      d    = wigner_little_d(j, beta)

      ! -- m' = 3/2, m = 3/2
      call check(error, d(4,4), cos(beta / 2) * (1 + cos(beta)) / 2, thr = atol)
      if(allocated(error)) return
      ! -- m' = 3/2, m = 1/2
      call check(error, d(4,3), -sqrt(three)/2 * (1 + cos(beta)) * sin(beta / 2), thr = atol)
      if(allocated(error)) return
      ! -- m' = 3/2, m = -1/2
      call check(error, d(4,2), sqrt(three)/2 * (1 - cos(beta)) * cos(beta / 2), thr = atol)
      if(allocated(error)) return
      ! -- m' = 3/2, m = -3/2
      call check(error, d(4,1), -(1 - cos(beta)) * sin(beta / 2) / 2, thr = atol)
      if(allocated(error)) return
      ! -- m' = 1/2, m = 1/2
      call check(error, d(3,3), (3*cos(beta) - 1) * cos(beta / 2) / 2, thr = atol)
      if(allocated(error)) return
      ! -- m' = 1/2, m = -1/2
      call check(error, d(3,2), -(3*cos(beta) + 1) * sin(beta / 2) / 2, thr = atol)
      if(allocated(error)) return

    enddo

    nullify(beta)

  end subroutine test_little_d_special_values_diag

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine test_largej_known(error)
    !! Test known values of d_{mn}(β)

    type(error_type), allocatable, intent(out) :: error

    integer :: ij, n, i, k, l
    real(rp) :: j, x, p0, p1, p2, worst, expected, m
    real(rp), allocatable :: d(:,:)

    real(rp), parameter :: beta = 0.9_rp
    real(rp), parameter :: jarray(*) = [4._rp, 25._rp, 101._rp/2._rp, 100._rp, 301._rp/2._rp]

    do ij=1, size(jarray, 1)
      j = jarray(ij)
      n = nint(2*j) + 1

      d = wigner_little_d(j, beta)

      ! -- d_{j,j}(β)  = cos(β/2)^(2j)
      call check(error, d(n,n), cos(beta/2)**(n-1), "d_{j,j}(β) = cos(β/2)", thr = atol_prop)
      if(allocated(error)) return

      ! -- d_{j,-j}(β) = sin(β/2)^(2j)
      call check(error, d(1,n), sin(beta/2)**(n-1), "d_{j,-j}(β) = sin(β/2)", thr = atol_prop)
      if(allocated(error)) return

      ! -- d_{0,0}(β)  = P_j(cosβ)
      if(mod(n, 2) .eq. 1) then
        x  = cos(beta)
        p0 = one
        p1 = x
        do l = 2, nint(j)
          p2 = ( (2*l - 1) * x * p1 - (l - 1) * p0 ) / l
          p0 = p1
          p1 = p2
        enddo
        call check(error, d((n+1)/2, (n+1)/2), p1, "d^j_{0,0}(β) = P_j(cosβ)", thr = atol_prop)
        if(allocated(error)) return
      endif

      ! -- d_{m,n} = (-1)^{j-n} δ(m,-n)
      d = wigner_little_d(j, pi)
      worst = zero
      do k = 1, n
        m = -j + k - 1
        do i = 1, n
          expected = zero
          if(i .eq. n + 1 - k) then
            expected = one
            if(mod(nint(j - m), 2) .eq. 1) expected = -one
          endif
          worst = max(worst, abs(d(i,k) - expected))
        enddo
      enddo

      call check(error, worst, zero, "d_{m,n} = (-1)^{j-n} δ(m,-n)", thr=atol_prop)
      if(allocated(error)) return

    enddo

  end subroutine test_largej_known

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine test_analytic_fallback(error)

    use wignerd, only: ANALYTIC_JMAX

    type(error_type), allocatable, intent(out) :: error

    real(rp) :: beta
    real(rp), allocatable :: da(:,:), dd(:,:)

    beta = 1.3_rp

    da = wigner_little_d(ANALYTIC_JMAX + 0.5_rp, beta, use_analytic = .true.)
    dd = wigner_little_d(ANALYTIC_JMAX + 0.5_rp, beta, use_analytic = .false.)

    call check(error, all(da .eq. dd), "analytica j > ANALYTIC_JMAX did not fall back to diagonalization")
    if(allocated(error)) return

    da = wigner_little_d(80.0_rp, beta, use_analytic = .true.)
    call check(error, ortho_error(da), zero, thr = atol_prop)
    if(allocated(error)) return

    da = wigner_little_d(ANALYTIC_JMAX, beta, use_analytic = .true.)
    dd = wigner_little_d(ANALYTIC_JMAX, beta)
    call check(error, any(da .ne. dd), "USE_ANALYTIC at ANALYTIC_JMAX did not use the analytic expression")
    if(allocated(error)) return

    ! -- it should also still be somewhat accurate at the limit
    call check(error, maxval(abs(da - dd)), zero, thr = 1e-8_rp)

  end subroutine test_analytic_fallback

! ================================================================================================================================ !
end module test_wignerd
! ================================================================================================================================ !

! ================================================================================================================================ !
program tester

  use, intrinsic :: iso_fortran_env, only : error_unit
  use testdrive, only : run_testsuite, new_testsuite, testsuite_type
  use test_wignerd, only: collect_wignerd

  implicit none

  integer :: stat, is
  type(testsuite_type), allocatable :: testsuites(:)
  character(len=*), parameter :: fmt = '("#", *(1x, a))'

  stat = 0

  testsuites = [ &
    new_testsuite("WignerD", collect_wignerd) &
    ]

  do is = 1, size(testsuites)
    write(error_unit, fmt) "Testing:", testsuites(is)%name
    call run_testsuite(testsuites(is)%collect, error_unit, stat)
  end do

  if (stat .gt. 0) then
    write(error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
    error stop
  end if

! ================================================================================================================================ !
end program tester
! ================================================================================================================================ !
