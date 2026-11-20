!  CPPSV_BV: Vector reverse for CPPSV — per-direction CPPTRS, then packed Hermitian A_bar.
!
!  =====================================================================
SUBROUTINE CPPSV_BV(uplo, n, npack, nrhs, ap, adb, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, npack, nrhs, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: ap(*), b(ldb, *)
  COMPLEX, INTENT(OUT) :: adb(ndir, npack)
  COMPLEX, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: i, j, k, ir, idir
  COMPLEX, ALLOCATABLE :: btmp(:, :)

  EXTERNAL :: CPPTRS

  info = 0

  DO idir = 1, ndir
    ALLOCATE(btmp(ldb, nrhs))
    DO ir = 1, nrhs
      DO i = 1, n
        btmp(i, ir) = bdb(idir, i, ir)
      END DO
    END DO
    CALL CPPTRS(uplo, n, nrhs, ap, btmp, ldb, info)
    IF (info /= 0) THEN
      DEALLOCATE(btmp)
      RETURN
    END IF
    DO ir = 1, nrhs
      DO i = 1, n
        bdb(idir, i, ir) = btmp(i, ir)
      END DO
    END DO

    IF (uplo == 'L' .or. uplo == 'l') THEN
      DO j = 1, n
        DO i = j, n
          k = i + (j - 1)*(2*n - j)/2
          adb(idir, k) = (0.0e0, 0.0e0)
          DO ir = 1, nrhs
            adb(idir, k) = adb(idir, k) + btmp(i, ir)*CONJG(b(j, ir)) + CONJG(btmp(j, ir))*b(i, ir)
          END DO
          IF (i == j) THEN
            adb(idir, k) = -0.5d0*adb(idir, k)
          ELSE
            adb(idir, k) = -adb(idir, k)
          END IF
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = 1, j
          k = i + (j - 1)*j/2
          adb(idir, k) = (0.0e0, 0.0e0)
          DO ir = 1, nrhs
            adb(idir, k) = adb(idir, k) + btmp(i, ir)*CONJG(b(j, ir)) + CONJG(btmp(j, ir))*b(i, ir)
          END DO
          IF (i == j) THEN
            adb(idir, k) = -0.5d0*adb(idir, k)
          ELSE
            adb(idir, k) = -adb(idir, k)
          END IF
        END DO
      END DO
    END IF
    DEALLOCATE(btmp)
  END DO

END SUBROUTINE CPPSV_BV
