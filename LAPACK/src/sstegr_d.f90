!  SSTEGR_D: Forward-mode differentiated SSTEGR (Single precision, Tridiagonal, RRR)
!
!  =====================================================================
!  OPTIMIZATION: Uses SGBMV for banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA (LDAB=3 rows × N cols)
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE SSTEGR_D(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, abstol, &
&                   m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, &
&                   iwork, liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range
  INTEGER, INTENT(IN) :: il, iu, ldz, liwork, lwork, n
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: isuppz(*), iwork(*)
  REAL, INTENT(INOUT) :: d(*), e(*)
  REAL, INTENT(IN) :: dd(*), ed(*)
  REAL, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  REAL :: work(*), workd(*)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  REAL, DIMENSION(:,:), ALLOCATABLE :: AB, Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: SSTEGR, SGEMM, SGBMV, SHADAMARD

!     .. Executable Statements ..

  CALL SSTEGR(JOBZ, RANGE, N, D, E, VL, VU, IL, IU, ABSTOL, M, W, Z, LDZ, &
&             ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  IF (INFO /= 0 .OR. M == 0) RETURN

  ! Store dA in banded format
  ALLOCATE(AB(LDAB, N))
  AB = 0.0e0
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
    CALL SGBMV('N', N, N, KL, KU, 1.0e0, AB, LDAB, Z(1,j), 1, 0.0e0, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp
  ALLOCATE(VtTdV(M, M))
  CALL SGEMM('T', 'N', M, M, N, 1.0e0, Z, LDZ, Temp, N, 0.0e0, VtTdV, M)

  ! Eigenvalue derivatives
  DO i = 1, M
    WD(i) = VtTdV(i, i)
  END DO

  ! Build F matrix
  ALLOCATE(Fmat(M, M))
  Fmat = 0.0e0
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) Fmat(i, j) = 1.0e0 / (W(j) - W(i))
    END DO
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVtTdV(M, M))
  CALL SHADAMARD('N', 'N', M, M, 1.0e0, Fmat, M, VtTdV, M, 0.0e0, FVtTdV, M)
  CALL SGEMM('N', 'N', N, M, M, 1.0e0, Z, LDZ, FVtTdV, M, 0.0e0, ZD, LDZ)

  DEALLOCATE(AB, Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE SSTEGR_D
