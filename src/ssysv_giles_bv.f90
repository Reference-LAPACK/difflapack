!  SSYSV_BV: Vector reverse for SSYSV — per-direction SSYTRS, then symmetric A_bar.
!
!  =====================================================================
SUBROUTINE SSYSV_BV(uplo, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  REAL, INTENT(IN) :: a(lda, *), b(ldb, *)
  REAL, INTENT(OUT) :: adb(ndir, lda, n)
  REAL, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: i, j, k, idir
  REAL :: btmp(ldb, nrhs)

  EXTERNAL :: SSYTRS

  info = 0

  DO idir = 1, ndir
    DO k = 1, nrhs
      DO i = 1, n
        btmp(i, k) = bdb(idir, i, k)
      END DO
    END DO
    CALL SSYTRS(uplo, n, nrhs, a, lda, ipiv, btmp, ldb, info)
    IF (info /= 0) THEN
      RETURN
    END IF
    DO k = 1, nrhs
      DO i = 1, n
        bdb(idir, i, k) = btmp(i, k)
      END DO
    END DO
    DO j = 1, n
      DO i = 1, n
        adb(idir, i, j) = 0.0e0
        DO k = 1, nrhs
          adb(idir, i, j) = adb(idir, i, j) + btmp(i, k)*b(j, k) + btmp(j, k)*b(i, k)
        END DO
        adb(idir, i, j) = -0.5e0*adb(idir, i, j)
      END DO
    END DO
  END DO

END SUBROUTINE SSYSV_BV
