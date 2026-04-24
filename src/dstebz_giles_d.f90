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
SUBROUTINE DSTEBZ_D(range, order, n, vl, vu, il, iu, abstol, d, dd, e, ed, &
&                   m, nsplit, w, wd, iblock, isplit, work, workd, iwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: range, order
  INTEGER, INTENT(IN) :: il, iu, n
  INTEGER, INTENT(OUT) :: info, m, nsplit
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iblock(*), isplit(*), iwork(*)
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*)
  DOUBLE PRECISION, INTENT(IN) :: dd(*), ed(*)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  DOUBLE PRECISION :: work(*), workd(*)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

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

  ! Call DSTEBZ
  CALL DSTEBZ(RANGE, ORDER, N, VL, VU, IL, IU, ABSTOL, D, E, &
&             M, NSPLIT, W, IBLOCK, ISPLIT, WORK, IWORK, INFO)
  IF (INFO /= 0 .OR. M == 0) RETURN

  ! Compute eigenvectors using DSTEIN
  ALLOCATE(z(n, m), work_stein(5*n), ifail(m))
  CALL DSTEIN(N, D, E, M, W, IBLOCK, ISPLIT, Z, N, WORK_STEIN, IWORK, IFAIL, INFO_INTERNAL)
  IF (INFO_INTERNAL /= 0) THEN
    DEALLOCATE(z, work_stein, ifail)
    RETURN
  END IF

  ! Store dA in banded format
  ALLOCATE(AB(LDAB, N))
  AB = ZERO
  DO j = 1, N
    AB(2, j) = DD(j)
  END DO
  DO j = 2, N
    AB(1, j) = ED(j-1)
  END DO
  DO j = 1, N-1
    AB(3, j) = ED(j)
  END DO

  ! Compute Temp = dA * V using DGBMV
  ALLOCATE(Temp(N, M))
  DO j = 1, M
    CALL DGBMV('N', N, N, KL, KU, ONE, AB, LDAB, Z(1,j), 1, ZERO, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp
  ALLOCATE(VtTdV(M, M))
  CALL DGEMM('T', 'N', M, M, N, ONE, Z, N, Temp, N, ZERO, VtTdV, M)

  ! Eigenvalue derivatives from diagonal
  DO i = 1, M
    WD(i) = VtTdV(i, i)
  END DO

  DEALLOCATE(z, work_stein, ifail, AB, Temp, VtTdV)

END SUBROUTINE DSTEBZ_D
