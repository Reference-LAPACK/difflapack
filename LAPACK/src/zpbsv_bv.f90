!  ZPBSV_BV: Vector reverse for ZPBSV.
!
!  =====================================================================
SUBROUTINE ZPBSV_BV(uplo, n, kd, nrhs, ab, adb, ldab, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, kd, nrhs, ldab, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: ab(ldab, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX*16, INTENT(OUT) :: adb(ndir, ldab, n)
  COMPLEX*16, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: i, j, k, idir, ilo, ihi, kr, info_rs
  LOGICAL :: lower
  COMPLEX*16, ALLOCATABLE :: btmp(:, :)

  EXTERNAL :: ZPBTRS

  info = 0
  lower = uplo == 'L' .or. uplo == 'l'

  DO idir = 1, ndir
    ALLOCATE(btmp(ldb, nrhs))
    DO k = 1, nrhs
      DO i = 1, n
        btmp(i, k) = bdb(idir, i, k)
      END DO
    END DO
    CALL ZPBTRS(uplo, n, kd, nrhs, ab, ldab, btmp, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      DEALLOCATE(btmp)
      RETURN
    END IF
    DO k = 1, nrhs
      DO i = 1, n
        bdb(idir, i, k) = btmp(i, k)
      END DO
    END DO

    adb(idir, 1:ldab, 1:n) = (0.0d0, 0.0d0)
    IF (lower) THEN
      DO j = 1, n
        ihi = min(n, j + kd)
        DO i = j, ihi
          kr = 1 + i - j
          DO k = 1, nrhs
            adb(idir, kr, j) = adb(idir, kr, j) + btmp(i, k)*CONJG(b(j, k)) &
                 + CONJG(btmp(j, k))*b(i, k)
          END DO
          IF (i == j) THEN
            adb(idir, kr, j) = -0.5d0 * adb(idir, kr, j)
          ELSE
            adb(idir, kr, j) = -adb(idir, kr, j)
          END IF
        END DO
      END DO
    ELSE
      DO j = 1, n
        ilo = max(1, j - kd)
        DO i = ilo, j
          kr = kd + 1 + i - j
          DO k = 1, nrhs
            adb(idir, kr, j) = adb(idir, kr, j) + btmp(i, k)*CONJG(b(j, k)) &
                 + CONJG(btmp(j, k))*b(i, k)
          END DO
          IF (i == j) THEN
            adb(idir, kr, j) = -0.5d0 * adb(idir, kr, j)
          ELSE
            adb(idir, kr, j) = -adb(idir, kr, j)
          END IF
        END DO
      END DO
    END IF
    DEALLOCATE(btmp)
  END DO

END SUBROUTINE ZPBSV_BV
