!  DGBSV_B: Reverse adjoint after DGBTRF + DGBTRS primal (same state as DGBSV).
!
!  B holds X; BDB holds X_bar on entry, B_bar on exit.  Band cotangent:
!    A_bar(i,j) = - sum_k B_bar(i,k) X(j,k)
!  stored at ADB(KL+KU+1+i-j, j) for each band index (i,j).
!
!  =====================================================================
SUBROUTINE DGBSV_B(n, kl, ku, nrhs, ab, adb, ldab, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, kl, ku, nrhs, ldab, ldb
  INTEGER, INTENT(IN) :: ipiv(*)
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: ab(ldab, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(ldab, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, ilo, ihi, kd, info_rs

  EXTERNAL :: DGBTRS

  info = 0

  CALL DGBTRS('T', n, kl, ku, nrhs, ab, ldab, ipiv, bdb, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  adb(1:ldab, 1:n) = 0.0d0
  DO j = 1, n
    ilo = max(1, j - ku)
    ihi = min(n, j + kl)
    DO i = ilo, ihi
      kd = kl + ku + 1 + i - j
      DO k = 1, nrhs
        adb(kd, j) = adb(kd, j) - bdb(i, k)*b(j, k)
      END DO
    END DO
  END DO

END SUBROUTINE DGBSV_B
