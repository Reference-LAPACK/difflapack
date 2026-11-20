!  ZGBSVX_D: Tangent using factors in AFB and solution X (TRANS like ZGBTRS).
!  AB and DAB use LAPACK DGBSVX band storage: AB(KU+1+i-j,j) = A(i,j); LDAB >= KL+KU+1.
!
!  =====================================================================
SUBROUTINE ZGBSVX_D(TRANS, N, KL, KU, NRHS, AB, DAB, LDAB, AFB, LDAFB, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, KL, KU, NRHS, LDAB, LDAFB, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE COMPLEX, INTENT(IN) :: AB(LDAB, *), DAB(LDAB, *), AFB(LDAFB, *), X(LDX, *)
  DOUBLE COMPLEX, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: I, J, IR, JLO, JHI, ILO, IHI, KD, INFO_RS

  EXTERNAL :: ZGBTRS

  SELECT CASE (TRANS)
  CASE ('N', 'n')
    DO IR = 1, NRHS
      DO I = 1, N
        JLO = MAX(1, I - KL)
        JHI = MIN(N, I + KU)
        DO J = JLO, JHI
          KD = KU + 1 + I - J
          BD(I, IR) = BD(I, IR) - DAB(KD, J) * X(J, IR)
        END DO
      END DO
    END DO
  CASE ('T', 't')
    DO IR = 1, NRHS
      DO J = 1, N
        ILO = MAX(1, J - KU)
        IHI = MIN(N, J + KL)
        DO I = ILO, IHI
          KD = KU + 1 + I - J
          BD(J, IR) = BD(J, IR) - DAB(KD, J) * X(I, IR)
        END DO
      END DO
    END DO
  CASE ('C', 'c')
    DO IR = 1, NRHS
      DO J = 1, N
        ILO = MAX(1, J - KU)
        IHI = MIN(N, J + KL)
        DO I = ILO, IHI
          KD = KU + 1 + I - J
          BD(J, IR) = BD(J, IR) - CONJG(DAB(KD, J)) * X(I, IR)
        END DO
      END DO
    END DO
  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT

  CALL ZGBTRS(TRANS, N, KL, KU, NRHS, AFB, LDAFB, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE ZGBSVX_D
