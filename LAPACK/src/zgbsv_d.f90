!  ZGBSV_D: Forward tangent for ZGBSV (complex*16 band).
!
!  =====================================================================
SUBROUTINE ZGBSV_D(n, kl, ku, nrhs, ab, dab, ldab, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, kl, ku, nrhs, ldab, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  COMPLEX*16, INTENT(INOUT) :: ab(ldab, *), b(ldb, *)
  COMPLEX*16, INTENT(IN) :: dab(ldab, *)
  COMPLEX*16, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: i, j, ir, jlo, jhi, kd, info_rs

  EXTERNAL :: ZGBTRF, ZGBTRS

  CALL ZGBTRF(n, n, kl, ku, ab, ldab, ipiv, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL ZGBTRS('N', n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  DO ir = 1, nrhs
    DO i = 1, n
      jlo = max(1, i - kl)
      jhi = min(n, i + ku)
      DO j = jlo, jhi
        kd = kl + ku + 1 + i - j
        bd(i, ir) = bd(i, ir) - dab(kd, j)*b(j, ir)
      END DO
    END DO
  END DO

  CALL ZGBTRS('N', n, kl, ku, nrhs, ab, ldab, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE ZGBSV_D
