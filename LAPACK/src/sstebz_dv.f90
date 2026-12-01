!  SSTEBZ_D: Forward-mode differentiated SSTEBZ (eigenvalues only)
!
!  SSTEBZ computes selected eigenvalues of a symmetric tridiagonal matrix.
!  This derivative routine internally computes eigenvectors (using SSTEIN)
!  to apply the Giles formula for eigenvalue derivatives.
!
!  =====================================================================
!  OPTIMIZATION: Uses SGBMV for banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA (LDAB=3 rows × N cols)
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE SSTEBZ_DV(range, order, n, vl, vu, il, iu, abstol, d, dd, e, ed, &
     m, nsplit, w, wd, iblock, isplit, work, workd, iwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: range, order
  INTEGER, INTENT(IN) :: il, iu, n, ndir
  INTEGER, INTENT(OUT) :: info, m, nsplit
  REAL, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iblock(n), isplit(n), iwork(3*n)
  REAL, INTENT(INOUT) :: d(*), e(*)
  REAL, INTENT(IN) :: dd(ndir, n), ed(ndir, n-1)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  REAL :: work(4*n), workd(ndir, 4*n)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  REAL, PARAMETER :: ONE = 1.0e0, ZERO = 0.0e0

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, info_internal

!     .. Local Arrays ..
  REAL, ALLOCATABLE :: z(:,:), work_stein(:)
  INTEGER, ALLOCATABLE :: ifail(:)
  REAL, ALLOCATABLE :: AB(:,:), Temp(:,:), VtTdV(:,:)

!     .. External Subroutines ..
  EXTERNAL :: SSTEBZ, SSTEIN, SGEMM, SGBMV

!     .. Executable Statements ..

  IF (n <= 0) THEN
    info = 0
    RETURN
  END IF

  block
    REAL :: d0(n), e0(max(1, n - 1))
    REAL :: dd_tmp(n), ed_tmp(max(1, n-1)), wd_tmp(n), workd_tmp(4*n)
    d0(1:n) = d(1:n)
    IF (n > 1) e0(1:n-1) = e(1:n-1)
    DO idir = 1, ndir
      d(1:n) = d0
      IF (n > 1) e(1:n-1) = e0
      dd_tmp(1:n) = dd(idir, 1:n)
      IF (n > 1) ed_tmp(1:n-1) = ed(idir, 1:n-1)
      workd_tmp(1:4*n) = workd(idir, 1:4*n)
      CALL SSTEBZ_D(range, &
&       order, &
&       n, &
&       vl, &
&       vu, &
&       il, &
&       iu, &
&       abstol, &
&       d, &
&       dd_tmp, &
&       e, &
&       ed_tmp, &
&       m, &
&       nsplit, &
&       w, &
&       wd_tmp, &
&       iblock, &
&       isplit, &
&       work, &
&       workd_tmp, &
&       iwork, &
&       info)
      wd(idir, 1:n) = wd_tmp(1:n)
    END DO
  end block

END SUBROUTINE SSTEBZ_DV
