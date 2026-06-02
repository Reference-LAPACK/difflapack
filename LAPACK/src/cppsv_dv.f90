!  CPPSV_DV: Vector forward for CPPSV (packed SPD).
!
!  =====================================================================
SUBROUTINE CPPSV_DV(uplo, n, npack, nrhs, ap, dap, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, npack, nrhs, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: ap(*), b(ldb, *)
  COMPLEX, INTENT(IN) :: dap(ndir, npack)
  COMPLEX, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0)
  INTEGER :: idir, ir, info_rs, i, j, k
  COMPLEX :: btmp(ldb, nrhs), dap1(npack)

  EXTERNAL :: CPPSV, CPPTRS, CHPMV

  CALL CPPSV(uplo, n, nrhs, ap, b, ldb, info)
  IF (info /= 0) RETURN

  DO idir = 1, ndir
    DO j = 1, nrhs
      DO i = 1, n
        btmp(i, j) = bd(idir, i, j)
      END DO
    END DO
    DO k = 1, npack
      dap1(k) = dap(idir, k)
    END DO
    DO ir = 1, nrhs
      CALL CHPMV(uplo, n, neg_one, dap1, b(1, ir), 1, one, btmp(1, ir), 1)
    END DO
    CALL CPPTRS(uplo, n, nrhs, ap, btmp, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    DO j = 1, nrhs
      DO i = 1, n
        bd(idir, i, j) = btmp(i, j)
      END DO
    END DO
  END DO

END SUBROUTINE CPPSV_DV
