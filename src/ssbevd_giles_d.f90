!  SSBEVD_D: Forward-mode differentiated SSBEVD (Single precision, Banded, Divide and Conquer)
!
!  =====================================================================
!  OPTIMIZATION: Uses SSBMV for symmetric banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O((KD+1)*N) for symmetric banded dA
!    - Memory savings: ~N²/(KD+1) for large N with small KD
!  =====================================================================
SUBROUTINE SSBEVD_D(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
&                   work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, lwork, liwork, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  REAL, INTENT(INOUT) :: ab(ldab, *)
  REAL, INTENT(IN) :: abd(ldab, *)
  REAL, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  REAL :: work(*), workd(*)
  INTEGER :: iwork(*)

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  REAL, DIMENSION(:,:), ALLOCATABLE :: Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: SSBEVD, SGEMM, SSBMV, SHADAMARD

!     .. Executable Statements ..

  CALL SSBEVD(JOBZ, UPLO, N, KD, AB, LDAB, W, Z, LDZ, WORK, LWORK, &
&             IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) RETURN

  ! Compute Temp = dA * V using SSBMV
  ALLOCATE(Temp(N, N))
  DO j = 1, N
    CALL SSBMV(UPLO, N, KD, 1.0e0, ABD, LDAB, Z(1,j), 1, 0.0e0, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp
  ALLOCATE(VtTdV(N, N))
  CALL SGEMM('T', 'N', N, N, N, 1.0e0, Z, LDZ, Temp, N, 0.0e0, VtTdV, N)

  ! Eigenvalue derivatives
  DO i = 1, N
    WD(i) = VtTdV(i, i)
  END DO

  ! Build F matrix
  ALLOCATE(Fmat(N, N))
  Fmat = 0.0e0
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) Fmat(i, j) = 1.0e0 / (W(j) - W(i))
    END DO
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVtTdV(N, N))
  CALL SHADAMARD('N', 'N', N, N, 1.0e0, Fmat, N, VtTdV, N, 0.0e0, FVtTdV, N)
  CALL SGEMM('N', 'N', N, N, N, 1.0e0, Z, LDZ, FVtTdV, N, 0.0e0, ZD, LDZ)

  DEALLOCATE(Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE SSBEVD_D
