!  DPBSV_D: Forward tangent for SPD band solve (DPBSV / DPBTRF storage).
!
!  Primal: DPBTRF + DPBTRS.  Tangent dX = A^{-1}(dB - dA*X) with symmetric dA in the
!  stored triangle (same convention as DPOSV_D for a full tangent matrix).
!
!  UPLO = 'L': AB(1+i-j,j) = A(i,j),  j <= i <= min(N,j+KD).
!  UPLO = 'U': AB(KD+1+i-j,j) = A(i,j),  max(1,j-KD) <= i <= j.
!
!  =====================================================================
SUBROUTINE DPBSV_D(uplo, n, kd, nrhs, ab, dab, ldab, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, kd, nrhs, ldab, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: dab(ldab, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: i, j, ir, jlo, jhi, jl1, kr, info_rs
  LOGICAL :: lower

  EXTERNAL :: DPBTRF, DPBTRS

  lower = uplo == 'L' .or. uplo == 'l'

  CALL DPBTRF(uplo, n, kd, ab, ldab, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL DPBTRS(uplo, n, kd, nrhs, ab, ldab, b, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  IF (lower) THEN
    DO ir = 1, nrhs
      DO i = 1, n
        jl1 = max(1, i - kd)
        DO j = jl1, i
          kr = 1 + i - j
          bd(i, ir) = bd(i, ir) - dab(kr, j)*b(j, ir)
        END DO
        jlo = i + 1
        jhi = min(n, i + kd)
        DO j = jlo, jhi
          kr = 1 + j - i
          bd(i, ir) = bd(i, ir) - dab(kr, i)*b(j, ir)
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
          bd(i, ir) = bd(i, ir) - dab(kr, j)*b(j, ir)
        END DO
        jlo = max(1, i - kd)
        jhi = i - 1
        DO j = jlo, jhi
          kr = kd + 1 + j - i
          bd(i, ir) = bd(i, ir) - dab(kr, i)*b(j, ir)
        END DO
      END DO
    END DO
  END IF

  CALL DPBTRS(uplo, n, kd, nrhs, ab, ldab, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE DPBSV_D
