!  DPBSV_DV: Vector forward — one DPBTRF + DPBTRS, then symmetric band matvec + DPBTRS per idir.
!
!  =====================================================================
SUBROUTINE DPBSV_DV(uplo, n, kd, nrhs, ab, dab, ldab, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, kd, nrhs, ldab, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, *), b(ldb, *)
  ! Test harness provides dab(ldab, n, ndir).
  DOUBLE PRECISION, INTENT(IN) :: dab(ndir, ldab, n)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  INTEGER :: i, j, ir, idir, jlo, jhi, jl1, kr, info_rs
  LOGICAL :: lower
  DOUBLE PRECISION :: btmp(ldb, nrhs)

  EXTERNAL :: DPBTRF, DPBTRS

  lower = uplo == 'L' .or. uplo == 'l'

  CALL DPBTRF(uplo, n, kd, ab, ldab, info)
  IF (info /= 0) RETURN

  CALL DPBTRS(uplo, n, kd, nrhs, ab, ldab, b, ldb, info_rs)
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
    IF (lower) THEN
      DO ir = 1, nrhs
        DO i = 1, n
          jl1 = max(1, i - kd)
          DO j = jl1, i
            kr = 1 + i - j
            btmp(i, ir) = btmp(i, ir) - dab(idir, kr, j)*b(j, ir)
          END DO
          jlo = i + 1
          jhi = min(n, i + kd)
          DO j = jlo, jhi
            kr = 1 + j - i
            btmp(i, ir) = btmp(i, ir) - dab(idir, kr, i)*b(j, ir)
          END DO
        END DO
      END DO
    ELSE
      DO ir = 1, nrhs
        DO i = 1, n
          jlo = i
          jhi = min(n, i + kd)
          DO j = jlo, jhi
            kr = kd + 1 + i - j
            btmp(i, ir) = btmp(i, ir) - dab(idir, kr, j)*b(j, ir)
          END DO
          jlo = max(1, i - kd)
          jhi = i - 1
          DO j = jlo, jhi
            kr = kd + 1 + j - i
            btmp(i, ir) = btmp(i, ir) - dab(idir, kr, i)*b(j, ir)
          END DO
        END DO
      END DO
    END IF
    CALL DPBTRS(uplo, n, kd, nrhs, ab, ldab, btmp, ldb, info_rs)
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

END SUBROUTINE DPBSV_DV
