!  SGBSV_D: Forward tangent for banded A X = B (SGBSV / SGBTRF storage).
!
!  Primal uses SGBTRF + SGBTRS (same factor layout as SGBSV).  Tangent:
!    dX = A^{-1} (dB - dA X),  with dA in the same band storage as AB.
!
!  Band entry A(i,j) is stored at AB(KL+KU+1+i-j, j) for
!    max(1,j-KU) <= i <= min(N,j+KL).
!
!  =====================================================================
SUBROUTINE SGBSV_D(n, kl, ku, nrhs, ab, dab, ldab, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, kl, ku, nrhs, ldab, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  REAL, INTENT(INOUT) :: ab(ldab, *), b(ldb, *)
  REAL, INTENT(IN) :: dab(ldab, *)
  REAL, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: i, j, ir, jlo, jhi, kd, info_rs

  EXTERNAL :: SGBTRF, SGBTRS

  CALL SGBTRF(n, n, kl, ku, ab, ldab, ipiv, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL SGBTRS('N', n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info_rs)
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

  CALL SGBTRS('N', n, kl, ku, nrhs, ab, ldab, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE SGBSV_D
