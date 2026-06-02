!  DGBSV_BV: Vector reverse — one DGBTRS('T', nrhs*ndir), then band A_bar per direction.
!
!  =====================================================================
SUBROUTINE DGBSV_BV(n, kl, ku, nrhs, ab, adb, ldab, ipiv, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, kl, ku, nrhs, ldab, ldb, ndir
  INTEGER, INTENT(IN) :: ipiv(*)
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: ab(ldab, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(OUT) :: adb(ndir, ldab, n)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: i, j, k, idir, ilo, ihi, kd, info_rs
  DOUBLE PRECISION, ALLOCATABLE :: btmp(:, :)

  EXTERNAL :: DGBTRS

  info = 0

  DO idir = 1, ndir
    ALLOCATE(btmp(ldb, nrhs))
    DO k = 1, nrhs
      DO i = 1, n
        btmp(i, k) = bdb(idir, i, k)
      END DO
    END DO
    CALL DGBTRS('T', n, kl, ku, nrhs, ab, ldab, ipiv, btmp, ldb, info_rs)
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

    adb(idir, 1:ldab, 1:n) = 0.0d0
    DO j = 1, n
      ilo = max(1, j - ku)
      ihi = min(n, j + kl)
      DO i = ilo, ihi
        kd = kl + ku + 1 + i - j
        DO k = 1, nrhs
          adb(idir, kd, j) = adb(idir, kd, j) - btmp(i, k)*b(j, k)
        END DO
      END DO
    END DO
    DEALLOCATE(btmp)
  END DO

END SUBROUTINE DGBSV_BV
