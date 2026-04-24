!  SSTEDC_D: Forward-mode differentiated SSTEDC (Single precision, Tridiagonal, D&C)
!
!  =====================================================================
!  OPTIMIZATION: Uses SGBMV for banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA (LDAB=3 rows × N cols)
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE SSTEDC_D(compz, n, d, dd, e, ed, z, zd, ldz, work, workd, lwork, &
&                   iwork, liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: compz
  INTEGER, INTENT(IN) :: ldz, lwork, liwork, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  REAL, INTENT(INOUT) :: d(*), e(*), z(ldz, *), zd(ldz, *)
  REAL, INTENT(INOUT) :: dd(*), ed(*)
  REAL :: work(*), workd(*)
  INTEGER :: iwork(*)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  REAL, DIMENSION(:,:), ALLOCATABLE :: AB, Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: SSTEDC, SGEMM, SGBMV, SHADAMARD

!     .. Executable Statements ..

  CALL SSTEDC(COMPZ, N, D, E, Z, LDZ, WORK, LWORK, IWORK, LIWORK, INFO)
  IF (INFO /= 0) RETURN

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
  ALLOCATE(Temp(N, N))
  DO j = 1, N
    CALL SGBMV('N', N, N, KL, KU, 1.0e0, AB, LDAB, Z(1,j), 1, 0.0e0, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp
  ALLOCATE(VtTdV(N, N))
  CALL SGEMM('T', 'N', N, N, N, 1.0e0, Z, LDZ, Temp, N, 0.0e0, VtTdV, N)

  ! Eigenvalue derivatives
  DO i = 1, N
    DD(i) = VtTdV(i, i)
  END DO

  ! Build F matrix
  ALLOCATE(Fmat(N, N))
  Fmat = 0.0e0
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) Fmat(i, j) = 1.0e0 / (D(j) - D(i))
    END DO
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVtTdV(N, N))
  CALL SHADAMARD('N', 'N', N, N, 1.0e0, Fmat, N, VtTdV, N, 0.0e0, FVtTdV, N)
  CALL SGEMM('N', 'N', N, N, N, 1.0e0, Z, LDZ, FVtTdV, N, 0.0e0, ZD, LDZ)

  DEALLOCATE(AB, Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE SSTEDC_D
