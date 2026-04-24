!  DSBEVX_D: Forward-mode differentiated DSBEVX (Symmetric Banded, Expert driver)
!
!  =====================================================================
!  OPTIMIZATION: Uses DSBMV for symmetric banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O((KD+1)*N) for symmetric banded dA
!    - Memory savings: ~N²/(KD+1) for large N with small KD
!  =====================================================================
SUBROUTINE DSBEVX_D(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, &
& vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, iwork, &
& ifail, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, kd, ldab, ldq, ldz, n
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(*), ifail(*)
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, *), q(ldq, *)
  DOUBLE PRECISION, INTENT(IN) :: abd(ldab, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION, INTENT(OUT) :: qd(ldq, *)
  DOUBLE PRECISION :: work(*), workd(*)

!     .. Parameters ..
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: DSBEVX, DGEMM, DSBMV, DHADAMARD

!     .. Executable Statements ..

  CALL DSBEVX(JOBZ, RANGE, UPLO, N, KD, AB, LDAB, Q, LDQ, VL, VU, IL, IU, &
&             ABSTOL, M, W, Z, LDZ, WORK, IWORK, IFAIL, INFO)
  
  IF (INFO /= 0 .OR. M == 0) THEN
    ! Initialize QD
    DO j = 1, N
      DO i = 1, N
        QD(i, j) = ZERO
      END DO
    END DO
    RETURN
  END IF

  ! Compute Temp = dA * V using DSBMV (only M columns needed)
  ALLOCATE(Temp(N, M))
  DO j = 1, M
    CALL DSBMV(UPLO, N, KD, ONE, ABD, LDAB, Z(1,j), 1, ZERO, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp (M×M result)
  ALLOCATE(VtTdV(M, M))
  CALL DGEMM('T', 'N', M, M, N, ONE, Z, LDZ, Temp, N, ZERO, VtTdV, M)

  ! Eigenvalue derivatives
  DO i = 1, M
    WD(i) = VtTdV(i, i)
  END DO

  ! Build F matrix (M×M)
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

  ! Initialize QD (tridiagonal form derivative - not fully implemented)
  DO j = 1, N
    DO i = 1, N
      QD(i, j) = ZERO
    END DO
  END DO

  DEALLOCATE(Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE DSBEVX_D
