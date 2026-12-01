!  ZGBSV_B: Reverse adjoint for ZGBSV (complex*16 band).
!
!  =====================================================================
SUBROUTINE ZGBSV_B(n, kl, ku, nrhs, ab, adb, ldab, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, kl, ku, nrhs, ldab, ldb
  INTEGER, INTENT(IN) :: ipiv(*)
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: ab(ldab, *), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: adb(ldab, *)
  COMPLEX*16, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, ilo, ihi, kd, info_rs

  EXTERNAL :: ZGBTRS

  info = 0

  CALL ZGBTRS('C', n, kl, ku, nrhs, ab, ldab, ipiv, bdb, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  adb(1:ldab, 1:n) = (0.0d0, 0.0d0)
  DO j = 1, n
    ilo = max(1, j - ku)
    ihi = min(n, j + kl)
    DO i = ilo, ihi
      kd = kl + ku + 1 + i - j
      DO k = 1, nrhs
        adb(kd, j) = adb(kd, j) - bdb(i, k)*CONJG(b(j, k))
      END DO
    END DO
  END DO

END SUBROUTINE ZGBSV_B
