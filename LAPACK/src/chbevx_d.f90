!  CHBEVX_D: Forward-mode differentiated CHBEVX (Hermitian Banded, Expert driver)
!
!  =====================================================================
!  OPTIMIZATION: Uses CHBMV for Hermitian banded matrix-vector multiply.
!  =====================================================================
SUBROUTINE CHBEVX_D(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, &
& vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, rwork, &
& iwork, ifail, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, kd, ldab, ldq, ldz, n
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(*), ifail(*)
  COMPLEX, INTENT(INOUT) :: ab(ldab, *), q(ldq, *)
  COMPLEX, INTENT(IN) :: abd(ldab, *)
  REAL, INTENT(OUT) :: w(*), wd(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  REAL, INTENT(OUT) :: qd(ldq, *)
  COMPLEX :: work(*), workd(*)
  REAL :: rwork(*)

!     .. Parameters ..
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0), CZERO = (0.0E0, 0.0E0)
  REAL, PARAMETER :: DZERO = 0.0E0

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: CHBEVX, CGEMM, CHBMV, CHADAMARD

!     .. Executable Statements ..

  CALL CHBEVX(JOBZ, RANGE, UPLO, N, KD, AB, LDAB, Q, LDQ, VL, VU, IL, IU, &
&             ABSTOL, M, W, Z, LDZ, WORK, RWORK, IWORK, IFAIL, INFO)

  IF (INFO /= 0 .OR. M == 0) THEN
    DO j = 1, N
      DO i = 1, N
        QD(i, j) = DZERO
      END DO
    END DO
    RETURN
  END IF

  ALLOCATE(Temp(N, M))
  DO j = 1, M
    CALL CHBMV(UPLO, N, KD, CONE, ABD, LDAB, Z(1,j), 1, CZERO, Temp(1,j), 1)
  END DO

  ALLOCATE(VtTdV(M, M))
  CALL CGEMM('C', 'N', M, M, N, CONE, Z, LDZ, Temp, N, CZERO, VtTdV, M)

  DO i = 1, M
    WD(i) = REAL(VtTdV(i, i))
  END DO

  ALLOCATE(Fmat(M, M))
  Fmat = CZERO
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) Fmat(i, j) = CONE / (W(j) - W(i))
    END DO
  END DO

  ALLOCATE(FVtTdV(M, M))
  CALL CHADAMARD('N', 'N', M, M, CONE, Fmat, M, VtTdV, M, CZERO, FVtTdV, M)
  CALL CGEMM('N', 'N', N, M, M, CONE, Z, LDZ, FVtTdV, M, CZERO, ZD, LDZ)

  DO j = 1, N
    DO i = 1, N
      QD(i, j) = DZERO
    END DO
  END DO

  DEALLOCATE(Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE CHBEVX_D
