! ================================================================================================================================ !
module wignerd__lapack_interface
  !! Select at build time which lapack implementation to use
  use wignerd__types, only: rp

  implicit none

  private

  public :: dstevd
  public :: dgemm

  interface dstevd
    !! Eigenvealues and eigenvectors of a real symmetric tridiag mtrx (LAPACK)
    subroutine dstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
      import rp
      character :: jobz
      integer   :: n
      real(rp)  :: d(*)
      real(rp)  :: e(*)
      real(rp)  :: z(ldz, *)
      integer   :: ldz
      real(rp)  :: work(*)
      integer   :: lwork
      integer   :: iwork(*)
      integer   :: liwork
      integer   :: info
    end subroutine
  end interface dstevd

  interface dgemm
    !! Literally just matrix multiplication (BLAS), but directly calling this was faster for
    !! large j when I was testing this.
    subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      import rp
      character :: transa
      character :: transb
      integer   :: m
      integer   :: n
      integer   :: k
      real(rp)  :: alpha
      real(rp)  :: a(lda, *)
      integer   :: lda
      real(rp)  :: b(ldb, *)
      integer   :: ldb
      real(rp)  :: beta
      real(rp)  :: c(ldc, *)
      integer   :: ldc
    end subroutine
  end interface dgemm

! ================================================================================================================================ !
end module wignerd__lapack_interface
! ================================================================================================================================ !
