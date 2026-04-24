!  DSBEVD_D: Forward-mode differentiated DSBEVD (Symmetric Banded, Divide and Conquer)
!
!  =====================================================================
!  OPTIMIZATION: Uses DSBMV for symmetric banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O((KD+1)*N) for symmetric banded dA
!    - Memory savings: ~N²/(KD+1) for large N with small KD
!  =====================================================================
SUBROUTINE DSBEVD_D(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
&                   work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, lwork, liwork, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, *)
  DOUBLE PRECISION, INTENT(IN) :: abd(ldab, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)
  INTEGER :: iwork(*)

!     .. Parameters ..
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: DSBEVD, DGEMM, DSBMV, DHADAMARD

!     .. Executable Statements ..

  CALL DSBEVD(JOBZ, UPLO, N, KD, AB, LDAB, W, Z, LDZ, WORK, LWORK, &
&             IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) RETURN

  ! Compute Temp = dA * V using DSBMV
  ALLOCATE(Temp(N, N))
  DO j = 1, N
    CALL DSBMV(UPLO, N, KD, ONE, ABD, LDAB, Z(1,j), 1, ZERO, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp
  ALLOCATE(VtTdV(N, N))
  CALL DGEMM('T', 'N', N, N, N, ONE, Z, LDZ, Temp, N, ZERO, VtTdV, N)

  ! Eigenvalue derivatives
  DO i = 1, N
    WD(i) = VtTdV(i, i)
  END DO

  ! Build F matrix
  ALLOCATE(Fmat(N, N))
  Fmat = ZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) Fmat(i, j) = ONE / (W(j) - W(i))
    END DO
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVtTdV(N, N))
  CALL DHADAMARD('N', 'N', N, N, ONE, Fmat, N, VtTdV, N, ZERO, FVtTdV, N)
  CALL DGEMM('N', 'N', N, N, N, ONE, Z, LDZ, FVtTdV, N, ZERO, ZD, LDZ)

  DEALLOCATE(Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE DSBEVD_D
