!  DSTEVD_D: Forward-mode differentiated DSTEVD (Double precision, Tridiagonal, D&C)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real symmetric tridiagonal matrix using the Giles formula.
!
!  =====================================================================
!  OPTIMIZATION NOTES:
!  -------------------
!  This implementation uses DGBMV (banded matrix-vector multiply) to avoid
!  expanding the tridiagonal derivative matrix to a full N×N dense matrix.
!
!  For tridiagonal matrices:
!    - KL = 1 (one subdiagonal), KU = 1 (one superdiagonal)
!    - LDAB = KL + KU + 1 = 3
!    - Banded storage: AB(1,j)=E(j-1), AB(2,j)=D(j), AB(3,j)=E(j)
!
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA (LDAB=3 rows × N cols)
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE DSTEVD_D(jobz, n, d, dd, e, ed, z, zd, ldz, work, workd, lwork, &
&                   iwork, liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: ldz, lwork, liwork, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION, INTENT(INOUT) :: dd(*), ed(*)
  DOUBLE PRECISION :: work(*), workd(*)
  INTEGER :: iwork(*)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: AB, Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: DSTEVD, DGEMM, DGBMV, DHADAMARD

!     .. Executable Statements ..

  CALL DSTEVD(JOBZ, N, D, E, Z, LDZ, WORK, LWORK, IWORK, LIWORK, INFO)
  IF (INFO /= 0) RETURN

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
  ALLOCATE(Temp(N, N))
  DO j = 1, N
    CALL DGBMV('N', N, N, KL, KU, ONE, AB, LDAB, Z(1,j), 1, ZERO, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp
  ALLOCATE(VtTdV(N, N))
  CALL DGEMM('T', 'N', N, N, N, ONE, Z, LDZ, Temp, N, ZERO, VtTdV, N)

  ! Eigenvalue derivatives
  DO i = 1, N
    DD(i) = VtTdV(i, i)
  END DO

  ! Build F matrix
  ALLOCATE(Fmat(N, N))
  Fmat = ZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) Fmat(i, j) = ONE / (D(j) - D(i))
    END DO
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVtTdV(N, N))
  CALL DHADAMARD('N', 'N', N, N, ONE, Fmat, N, VtTdV, N, ZERO, FVtTdV, N)
  CALL DGEMM('N', 'N', N, N, N, ONE, Z, LDZ, FVtTdV, N, ZERO, ZD, LDZ)

  DEALLOCATE(AB, Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE DSTEVD_D
