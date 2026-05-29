!  CGBSV_B: Reverse adjoint for CGBSV (complex band).
!
!  =====================================================================
SUBROUTINE CGBSV_B(n, kl, ku, nrhs, ab, adb, ldab, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, kl, ku, nrhs, ldab, ldb
  INTEGER, INTENT(IN) :: ipiv(*)
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: ab(ldab, *), b(ldb, *)
  COMPLEX, INTENT(OUT) :: adb(ldab, *)
  COMPLEX, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, ilo, ihi, kd, info_rs

  EXTERNAL :: CGBTRS

  info = 0

  CALL CGBTRS('C', n, kl, ku, nrhs, ab, ldab, ipiv, bdb, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  adb(1:ldab, 1:n) = (0.0e0, 0.0e0)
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

END SUBROUTINE CGBSV_B
