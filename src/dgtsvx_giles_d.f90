!  DGTSVX_D: Tangent using tridiagonals DL,D,DU (original) and factors DLF,DF,DUF,DU2,IPIV.
!
!  =====================================================================
SUBROUTINE DGTSVX_D(TRANS, N, NRHS, DL, DLDL, D, DD, DU, DUDU, DLF, DF, DUF, DU2, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(IN) :: IPIV(*)
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: DL(*), D(*), DU(*), DLF(*), DF(*), DUF(*), DU2(*), X(LDX, *)
  DOUBLE PRECISION, INTENT(IN) :: DLDL(*), DD(*), DUDU(*)
  DOUBLE PRECISION, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: I, J, IR, INFO_RS

  EXTERNAL :: DGTTRS

  SELECT CASE (TRANS)
  CASE ('N', 'n')
    DO IR = 1, NRHS
      DO I = 1, N
        BD(I, IR) = BD(I, IR) - DD(I) * X(I, IR)
        IF (N > 1) THEN
          IF (I > 1) BD(I, IR) = BD(I, IR) - dldl( I - 1) * X(I - 1, IR)
          IF (I < N) BD(I, IR) = BD(I, IR) - dudu( I) * X(I + 1, IR)
        END IF
      END DO
    END DO
  CASE ('T', 't')
    IF (N == 1) THEN
      DO IR = 1, NRHS
        BD(1, IR) = BD(1, IR) - DD(1) * X(1, IR)
      END DO
    ELSE
      DO IR = 1, NRHS
        BD(1, IR) = BD(1, IR) - DD(1) * X(1, IR) - DLDL(1) * X(2, IR)
        DO J = 2, N - 1
          BD(J, IR) = BD(J, IR) - dudu( J - 1) * X(J - 1, IR) - DD(J) * X(J, IR) - dldl( J) * X(J + 1, IR)
        END DO
        BD(N, IR) = BD(N, IR) - dudu( N - 1) * X(N - 1, IR) - DD(N) * X(N, IR)
      END DO
    END IF
  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT

  CALL DGTTRS(TRANS, N, NRHS, DLF, DF, DUF, DU2, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE DGTSVX_D
