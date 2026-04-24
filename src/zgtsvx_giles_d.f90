!  ZGTSVX_D
!  =====================================================================
SUBROUTINE ZGTSVX_D(TRANS, N, NRHS, DL, DLDL, D, DD, DU, DUDU, DLF, DF, DUF, DU2, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(IN) :: IPIV(*)
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX*16, INTENT(IN) :: DL(*), D(*), DU(*), DLF(*), DF(*), DUF(*), DU2(*), X(LDX, *)
  COMPLEX*16, INTENT(IN) :: DLDL(*), DD(*), DUDU(*)
  COMPLEX*16, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: I, J, IR, INFO_RS

  EXTERNAL :: ZGTTRS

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
  CASE ('C', 'c')
    IF (N == 1) THEN
      DO IR = 1, NRHS
        BD(1, IR) = BD(1, IR) - CONJG(DD(1)) * X(1, IR)
      END DO
    ELSE
      DO IR = 1, NRHS
        BD(1, IR) = BD(1, IR) - CONJG(DD(1)) * X(1, IR) - CONJG(DLDL(1)) * X(2, IR)
        DO J = 2, N - 1
          BD(J, IR) = BD(J, IR) - CONJG(dudu( J - 1)) * X(J - 1, IR) - CONJG(DD(J)) * X(J, IR) - CONJG(dldl( J)) * X(J + 1, IR)
        END DO
        BD(N, IR) = BD(N, IR) - CONJG(dudu( N - 1)) * X(N - 1, IR) - CONJG(DD(N)) * X(N, IR)
      END DO
    END IF
  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT

  CALL ZGTTRS(TRANS, N, NRHS, DLF, DF, DUF, DU2, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE ZGTSVX_D
