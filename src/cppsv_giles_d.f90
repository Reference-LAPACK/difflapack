!  CPPSV_D: Forward tangent for CPPSV (Hermitian SPD packed).
!
!  =====================================================================
SUBROUTINE CPPSV_D(uplo, n, nrhs, ap, dap, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: ap(*), b(ldb, *)
  COMPLEX, INTENT(IN) :: dap(*)
  COMPLEX, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0)
  INTEGER :: ir, info_rs

  EXTERNAL :: CPPSV, CPPTRS, CHPMV

  CALL CPPSV(uplo, n, nrhs, ap, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO ir = 1, nrhs
    CALL CHPMV(uplo, n, neg_one, dap, b(1, ir), 1, one, bd(1, ir), 1)
  END DO
  CALL CPPTRS(uplo, n, nrhs, ap, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE CPPSV_D
