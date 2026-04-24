!  SSBEVX_D: Forward-mode differentiated SSBEVX (Single precision, Banded, Expert driver)
!
!  =====================================================================
!  OPTIMIZATION: Uses SSBMV for symmetric banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O((KD+1)*N) for symmetric banded dA
!    - Memory savings: ~N²/(KD+1) for large N with small KD
!  =====================================================================
SUBROUTINE SSBEVX_D(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, &
& vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, iwork, &
& ifail, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, kd, ldab, ldq, ldz, n
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(*), ifail(*)
  REAL, INTENT(INOUT) :: ab(ldab, *), q(ldq, *)
  REAL, INTENT(IN) :: abd(ldab, *)
  REAL, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  REAL, INTENT(OUT) :: qd(ldq, *)
  REAL :: work(*), workd(*)

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  REAL, DIMENSION(:,:), ALLOCATABLE :: Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: SSBEVX, SGEMM, SSBMV, SHADAMARD

!     .. Executable Statements ..

  CALL SSBEVX(JOBZ, RANGE, UPLO, N, KD, AB, LDAB, Q, LDQ, VL, VU, IL, IU, &
&             ABSTOL, M, W, Z, LDZ, WORK, IWORK, IFAIL, INFO)
  
  IF (INFO /= 0 .OR. M == 0) THEN
    ! Initialize QD
    DO j = 1, N
      DO i = 1, N
        QD(i, j) = 0.0e0
      END DO
    END DO
    RETURN
  END IF

  ! Compute Temp = dA * V using SSBMV (only M columns needed)
  ALLOCATE(Temp(N, M))
  DO j = 1, M
    CALL SSBMV(UPLO, N, KD, 1.0e0, ABD, LDAB, Z(1,j), 1, 0.0e0, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp (M×M result)
  ALLOCATE(VtTdV(M, M))
  CALL SGEMM('T', 'N', M, M, N, 1.0e0, Z, LDZ, Temp, N, 0.0e0, VtTdV, M)

  ! Eigenvalue derivatives
  DO i = 1, M
    WD(i) = VtTdV(i, i)
  END DO

  ! Build F matrix (M×M)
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

  ! Initialize QD (tridiagonal form derivative - not fully implemented)
  DO j = 1, N
    DO i = 1, N
      QD(i, j) = 0.0e0
    END DO
  END DO

  DEALLOCATE(Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE SSBEVX_D
