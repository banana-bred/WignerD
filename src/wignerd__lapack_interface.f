! ================================================================================================================================ !
module wignerd__lapack_interface
  !! Select at build time which lapack implementation to use
  use wignerd__types, only: rp

  implicit none

  private

  public :: zhbev
  public :: zgemm

  interface zhbev
    !! This interface exists in case the user wants to use their own
    !! implementation of the LAPACK routine `ZHBEV` and not the one
    !! found in the standard library.
    subroutine zhbev(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, rwork, info)
      import rp
      character   :: jobz
      character   :: uplo
      integer     :: n
      integer     :: kd
      complex(rp) :: ab(ldab, *)
      integer     :: ldab
      real(rp)    :: w(*)
      complex(rp) :: z(ldz, *)
      integer     :: ldz
      complex(rp) :: work(*)
      real(rp)    :: rwork(*)
      integer     :: info
    end subroutine
  end interface zhbev

  interface zgemm
    subroutine zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      import rp
      character   :: transa
      character   :: transb
      integer     :: m
      integer     :: n
      integer     :: k
      complex(rp) :: alpha
      complex(rp) :: a(lda, *)
      integer     :: lda
      complex(rp) :: b(ldb, *)
      integer     :: ldb
      complex(rp) :: beta
      complex(rp) :: c(ldc, *)
      integer     :: ldc
    end subroutine
  end interface zgemm

! ================================================================================================================================ !
end module wignerd__lapack_interface
! ================================================================================================================================ !
