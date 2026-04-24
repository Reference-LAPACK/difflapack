!  ZHPSV_DV: Vector forward for ZHPSV (packed Hermitian indefinite).
!
!  =====================================================================
SUBROUTINE ZHPSV_DV(uplo, n, npack, nrhs, ap, dap, ipiv, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, npack, nrhs, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  COMPLEX*16, INTENT(INOUT) :: ap(*), b(ldb, *)
  COMPLEX*16, INTENT(IN) :: dap(ndir, npack)
  COMPLEX*16, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: idir, ir, info_rs, i, j, k
  COMPLEX*16 :: btmp(ldb, nrhs), dap1(npack)

  EXTERNAL :: ZHPSV, ZHPTRS, ZHPMV

  CALL ZHPSV(uplo, n, nrhs, ap, ipiv, b, ldb, info)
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
      CALL ZHPMV(uplo, n, neg_one, dap1, b(1, ir), 1, one, btmp(1, ir), 1)
    END DO
    CALL ZHPTRS(uplo, n, nrhs, ap, ipiv, btmp, ldb, info_rs)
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

END SUBROUTINE ZHPSV_DV
