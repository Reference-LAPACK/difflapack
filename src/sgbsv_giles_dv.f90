!  SGBSV_DV: Vector forward — one SGBTRF + SGBTRS, then band matvec + SGBTRS per direction.
!
!  =====================================================================
SUBROUTINE SGBSV_DV(n, kl, ku, nrhs, ab, dab, ldab, ipiv, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, kl, ku, nrhs, ldab, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  REAL, INTENT(INOUT) :: ab(ldab, *), b(ldb, *)
  REAL, INTENT(IN) :: dab(ndir, ldab, n)
  REAL, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  INTEGER :: i, j, ir, idir, jlo, jhi, kd, info_rs
  REAL :: btmp(ldb, nrhs)

  EXTERNAL :: SGBTRF, SGBTRS

  CALL SGBTRF(n, n, kl, ku, ab, ldab, ipiv, info)
  IF (info /= 0) RETURN

  CALL SGBTRS('N', n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  DO idir = 1, ndir
    DO ir = 1, nrhs
      DO i = 1, n
        btmp(i, ir) = bd(idir, i, ir)
      END DO
    END DO
    DO ir = 1, nrhs
      DO i = 1, n
        jlo = max(1, i - kl)
        jhi = min(n, i + ku)
        DO j = jlo, jhi
          kd = kl + ku + 1 + i - j
          btmp(i, ir) = btmp(i, ir) - dab(idir, kd, j)*b(j, ir)
        END DO
      END DO
    END DO
    CALL SGBTRS('N', n, kl, ku, nrhs, ab, ldab, ipiv, btmp, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    DO ir = 1, nrhs
      DO i = 1, n
        bd(idir, i, ir) = btmp(i, ir)
      END DO
    END DO
  END DO

END SUBROUTINE SGBSV_DV
