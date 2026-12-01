!  ZHBEVX_D: Forward-mode differentiated ZHBEVX (Hermitian Banded, Expert driver)
!
!  =====================================================================
!  OPTIMIZATION: Uses ZHBMV for Hermitian banded matrix-vector multiply.
!  =====================================================================
SUBROUTINE ZHBEVX_D(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, &
& vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, rwork, &
& iwork, ifail, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, kd, ldab, ldq, ldz, n
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(*), ifail(*)
  COMPLEX*16, INTENT(INOUT) :: ab(ldab, *), q(ldq, *)
  COMPLEX*16, INTENT(IN) :: abd(ldab, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION, INTENT(OUT) :: qd(ldq, *)
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*)

!     .. Parameters ..
  COMPLEX*16, PARAMETER :: CONE = (1.0d0, 0.0d0), CZERO = (0.0d0, 0.0d0)
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0d0

!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  COMPLEX*16, DIMENSION(:,:), ALLOCATABLE :: Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: ZHBEVX, ZGEMM, ZHBMV, ZHADAMARD

!     .. Executable Statements ..

  CALL ZHBEVX(JOBZ, RANGE, UPLO, N, KD, AB, LDAB, Q, LDQ, VL, VU, IL, IU, &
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
    CALL ZHBMV(UPLO, N, KD, CONE, ABD, LDAB, Z(1,j), 1, CZERO, Temp(1,j), 1)
  END DO

  ALLOCATE(VtTdV(M, M))
  CALL ZGEMM('C', 'N', M, M, N, CONE, Z, LDZ, Temp, N, CZERO, VtTdV, M)

  DO i = 1, M
    WD(i) = DBLE(VtTdV(i, i))
  END DO

  ALLOCATE(Fmat(M, M))
  Fmat = CZERO
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) Fmat(i, j) = CONE / (W(j) - W(i))
    END DO
  END DO

  ALLOCATE(FVtTdV(M, M))
  CALL ZHADAMARD('N', 'N', M, M, CONE, Fmat, M, VtTdV, M, CZERO, FVtTdV, M)
  CALL ZGEMM('N', 'N', N, M, M, CONE, Z, LDZ, FVtTdV, M, CZERO, ZD, LDZ)

  DO j = 1, N
    DO i = 1, N
      QD(i, j) = DZERO
    END DO
  END DO

  DEALLOCATE(Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE ZHBEVX_D
