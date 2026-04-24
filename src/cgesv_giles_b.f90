!  CGESV_B: Reverse adjoint for CGESV (Frobenius / conjugate-transpose solve chain).
!
!  =====================================================================
SUBROUTINE CGESV_B(n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(OUT) :: adb(lda, *)
  COMPLEX, INTENT(INOUT) :: bdb(ldb, *)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), czero = (0.0e0, 0.0e0)
  INTEGER :: i, j, info_rs

  EXTERNAL :: CGETRS, CGEMM

  info = 0

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = czero
    END DO
  END DO

  CALL CGETRS('C', n, nrhs, a, lda, ipiv, bdb, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  CALL CGEMM('N', 'C', n, n, nrhs, neg_one, bdb, ldb, b, ldb, czero, adb, lda)

END SUBROUTINE CGESV_B
