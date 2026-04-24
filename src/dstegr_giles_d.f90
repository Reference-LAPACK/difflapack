!  DSTEGR_D: Forward-mode differentiated DSTEGR (Double precision, Tridiagonal, RRR)
!
!  =====================================================================
!  OPTIMIZATION: Uses DGBMV for banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA (LDAB=3 rows × N cols)
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE DSTEGR_D(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, abstol, &
&                   m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, &
&                   iwork, liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range
  INTEGER, INTENT(IN) :: il, iu, ldz, liwork, lwork, n
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: isuppz(*), iwork(*)
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*)
  DOUBLE PRECISION, INTENT(IN) :: dd(*), ed(*)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: AB, Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: DSTEGR, DGEMM, DGBMV, DHADAMARD

!     .. Executable Statements ..

  CALL DSTEGR(JOBZ, RANGE, N, D, E, VL, VU, IL, IU, ABSTOL, M, W, Z, LDZ, &
&             ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  IF (INFO /= 0 .OR. M == 0) RETURN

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
  CALL DGEMM('T', 'N', M, M, N, ONE, Z, LDZ, Temp, N, ZERO, VtTdV, M)

  ! Eigenvalue derivatives
  DO i = 1, M
    WD(i) = VtTdV(i, i)
  END DO

  ! Build F matrix
  ALLOCATE(Fmat(M, M))
  Fmat = ZERO
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) Fmat(i, j) = ONE / (W(j) - W(i))
    END DO
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVtTdV(M, M))
  CALL DHADAMARD('N', 'N', M, M, ONE, Fmat, M, VtTdV, M, ZERO, FVtTdV, M)
  CALL DGEMM('N', 'N', N, M, M, ONE, Z, LDZ, FVtTdV, M, ZERO, ZD, LDZ)

  DEALLOCATE(AB, Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE DSTEGR_D
