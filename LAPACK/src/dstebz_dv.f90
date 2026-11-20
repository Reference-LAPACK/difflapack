!  DSTEBZ_D: Forward-mode differentiated DSTEBZ (eigenvalues only)
!
!  DSTEBZ computes selected eigenvalues of a symmetric tridiagonal matrix.
!  This derivative routine internally computes eigenvectors (using DSTEIN)
!  to apply the Giles formula for eigenvalue derivatives.
!
!  =====================================================================
!  OPTIMIZATION: Uses DGBMV for banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA (LDAB=3 rows × N cols)
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE DSTEBZ_DV(range, order, n, vl, vu, il, iu, abstol, d, dd, e, ed, &
     m, nsplit, w, wd, iblock, isplit, work, workd, iwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: range, order
  INTEGER, INTENT(IN) :: il, iu, n, ndir
  INTEGER, INTENT(OUT) :: info, m, nsplit
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iblock(n), isplit(n), iwork(3*n)
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*)
  DOUBLE PRECISION, INTENT(IN) :: dd(ndir, n), ed(ndir, n-1)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  DOUBLE PRECISION :: work(4*n), workd(ndir, 4*n)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, info_internal

!     .. Local Arrays ..
  DOUBLE PRECISION, ALLOCATABLE :: z(:,:), work_stein(:)
  INTEGER, ALLOCATABLE :: ifail(:)
  DOUBLE PRECISION, ALLOCATABLE :: AB(:,:), Temp(:,:), VtTdV(:,:)

!     .. External Subroutines ..
  EXTERNAL :: DSTEBZ, DSTEIN, DGEMM, DGBMV

!     .. Executable Statements ..

  IF (n <= 0) THEN
    info = 0
    RETURN
  END IF

  block
    DOUBLE PRECISION :: d0(n), e0(max(1, n - 1))
    DOUBLE PRECISION :: dd_tmp(n), ed_tmp(max(1, n-1)), wd_tmp(n), workd_tmp(4*n)
    d0(1:n) = d(1:n)
    IF (n > 1) e0(1:n-1) = e(1:n-1)
    DO idir = 1, ndir
      d(1:n) = d0
      IF (n > 1) e(1:n-1) = e0
      dd_tmp(1:n) = dd(idir, 1:n)
      IF (n > 1) ed_tmp(1:n-1) = ed(idir, 1:n-1)
      workd_tmp(1:4*n) = workd(idir, 1:4*n)
      CALL DSTEBZ_D(range, &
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

END SUBROUTINE DSTEBZ_DV
