!  DPBSVX_D: SPD band expert — factors in AFB; original AB tangent DAB; solution X.
!
!  =====================================================================
SUBROUTINE DPBSVX_D(UPLO, N, KD, NRHS, AB, DAB, LDAB, AFB, LDAFB, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, KD, NRHS, LDAB, LDAFB, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: AB(LDAB, *), DAB(LDAB, *), AFB(LDAFB, *), X(LDX, *)
  DOUBLE PRECISION, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: I, J, IR, JLO, JHI, JL1, KR, INFO_RS
  LOGICAL :: LOWER

  EXTERNAL :: DPBTRS

  LOWER = UPLO == 'L' .OR. UPLO == 'l'

  IF (LOWER) THEN
    DO IR = 1, NRHS
      DO I = 1, N
        JL1 = MAX(1, I - KD)
        DO J = JL1, I
          KR = 1 + I - J
          BD(I, IR) = BD(I, IR) - DAB(KR, J) * X(J, IR)
        END DO
        JLO = I + 1
        JHI = MIN(N, I + KD)
        DO J = JLO, JHI
          KR = 1 + J - I
          BD(I, IR) = BD(I, IR) - DAB(KR, I) * X(J, IR)
        END DO
      END DO
    END DO
  ELSE
    DO IR = 1, NRHS
      DO I = 1, N
        JLO = I
        JHI = MIN(N, I + KD)
        DO J = JLO, JHI
          KR = KD + 1 + I - J
          BD(I, IR) = BD(I, IR) - DAB(KR, J) * X(J, IR)
        END DO
        JLO = MAX(1, I - KD)
        JHI = I - 1
        DO J = JLO, JHI
          KR = KD + 1 + J - I
          BD(I, IR) = BD(I, IR) - DAB(KR, I) * X(J, IR)
        END DO
      END DO
    END DO
  END IF

  CALL DPBTRS(UPLO, N, KD, NRHS, AFB, LDAFB, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE DPBSVX_D
