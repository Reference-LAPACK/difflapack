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
SUBROUTINE SSTEBZ_D(range, order, n, vl, vu, il, iu, abstol, d, dd, e, ed, &
&                   m, nsplit, w, wd, iblock, isplit, work, workd, iwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: range, order
  INTEGER, INTENT(IN) :: il, iu, n
  INTEGER, INTENT(OUT) :: info, m, nsplit
  REAL, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iblock(*), isplit(*), iwork(*)
  REAL, INTENT(INOUT) :: d(*), e(*)
  REAL, INTENT(IN) :: dd(*), ed(*)
  REAL, INTENT(OUT) :: w(*), wd(*)
  REAL :: work(*), workd(*)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  REAL, PARAMETER :: ONE = 1.0e0, ZERO = 0.0e0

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

  ! Call SSTEBZ
  CALL SSTEBZ(RANGE, ORDER, N, VL, VU, IL, IU, ABSTOL, D, E, &
&             M, NSPLIT, W, IBLOCK, ISPLIT, WORK, IWORK, INFO)
  IF (INFO /= 0 .OR. M == 0) RETURN

  ! Compute eigenvectors using SSTEIN
  ALLOCATE(z(n, m), work_stein(5*n), ifail(m))
  CALL SSTEIN(N, D, E, M, W, IBLOCK, ISPLIT, Z, N, WORK_STEIN, IWORK, IFAIL, INFO_INTERNAL)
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

  ! Compute Temp = dA * V using SGBMV
  ALLOCATE(Temp(N, M))
  DO j = 1, M
    CALL SGBMV('N', N, N, KL, KU, ONE, AB, LDAB, Z(1,j), 1, ZERO, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp
  ALLOCATE(VtTdV(M, M))
  CALL SGEMM('T', 'N', M, M, N, ONE, Z, N, Temp, N, ZERO, VtTdV, M)

  ! Eigenvalue derivatives from diagonal
  DO i = 1, M
    WD(i) = VtTdV(i, i)
  END DO

  DEALLOCATE(z, work_stein, ifail, AB, Temp, VtTdV)

END SUBROUTINE SSTEBZ_D
