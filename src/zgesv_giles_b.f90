!  ZGESV_B: Reverse adjoint for ZGESV (Frobenius / conjugate-transpose solve chain).
!
!  =====================================================================
SUBROUTINE ZGESV_B(n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX*16, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: adb(lda, *)
  COMPLEX*16, INTENT(INOUT) :: bdb(ldb, *)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), czero = (0.0d0, 0.0d0)
  INTEGER :: i, j, info_rs

  EXTERNAL :: ZGETRS, ZGEMM

  info = 0

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = czero
    END DO
  END DO

  CALL ZGETRS('C', n, nrhs, a, lda, ipiv, bdb, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  CALL ZGEMM('N', 'C', n, n, nrhs, neg_one, bdb, ldb, b, ldb, czero, adb, lda)

END SUBROUTINE ZGESV_B
