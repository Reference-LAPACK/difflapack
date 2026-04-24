!  DGTSVX_B: Reverse tridiagonal adjoint (factors DLF..IPIV; primal X).
!
!  =====================================================================
SUBROUTINE DGTSVX_B(TRANS, N, NRHS, DL, DDL, D, DD, DU, DDU, DLF, DF, DUF, DU2, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(IN) :: IPIV(*)
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: DL(*), D(*), DU(*), DLF(*), DF(*), DUF(*), DU2(*), X(LDX, *)
  DOUBLE PRECISION, INTENT(OUT) :: DDL(MAX(1, N - 1)), DD(N), DDU(MAX(1, N - 1))
  DOUBLE PRECISION, INTENT(INOUT) :: BDB(LDB, *)

  CHARACTER(1) :: TS
  INTEGER :: I, J, K, NM1, INFO_RS

  EXTERNAL :: DGTTRS

  INFO = 0
  NM1 = N - 1
  IF (TRANS == 'N' .OR. TRANS == 'n') THEN
    TS = 'T'
  ELSE
    TS = 'N'
  END IF

  CALL DGTTRS(TS, N, NRHS, DLF, DF, DUF, DU2, IPIV, BDB, LDB, INFO_RS)
  IF (INFO_RS /= 0) THEN
    INFO = INFO_RS
    RETURN
  END IF

  DO I = 1, N
    DD(I) = 0.0D0
    DO K = 1, NRHS
      DD(I) = DD(I) - BDB(I, K) * X(I, K)
    END DO
  END DO

  IF (NM1 >= 1) THEN
    DO J = 1, NM1
      ddl( J) = 0.0D0
      ddu( J) = 0.0D0
      DO K = 1, NRHS
        ddl( J) = ddl( J) - BDB(J + 1, K) * X(J, K)
        ddu( J) = ddu( J) - BDB(J, K) * X(J + 1, K)
      END DO
    END DO
  END IF
END SUBROUTINE DGTSVX_B
