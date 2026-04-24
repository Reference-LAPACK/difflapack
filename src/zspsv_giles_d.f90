!  ZSPSV_D: Forward tangent for ZSPSV (complex symmetric indefinite packed).
!
!  =====================================================================
SUBROUTINE ZSPSV_D(uplo, n, nrhs, ap, dap, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  COMPLEX*16, INTENT(INOUT) :: ap(*), b(ldb, *)
  COMPLEX*16, INTENT(IN) :: dap(*)
  COMPLEX*16, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: ir, info_rs

  EXTERNAL :: ZSPSV, ZSPTRS, ZSPMV

  CALL ZSPSV(uplo, n, nrhs, ap, ipiv, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO ir = 1, nrhs
    CALL ZSPMV(uplo, n, neg_one, dap, b(1, ir), 1, one, bd(1, ir), 1)
  END DO
  CALL ZSPTRS(uplo, n, nrhs, ap, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE ZSPSV_D
