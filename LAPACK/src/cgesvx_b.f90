!  CGESVX_B: Reverse adjoint after CGESVX (LU in AF, solution in X, not in B).
!
!  =====================================================================
SUBROUTINE CGESVX_B(TRANS, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX, INTENT(OUT) :: ADB(LDAF, *)
  COMPLEX, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, INFO_RS

  EXTERNAL :: CGETRS, CGEMM

  INFO = 0

  DO J = 1, N
    DO I = 1, N
      ADB(I, J) = (0.0e0, 0.0e0)
    END DO
  END DO

  SELECT CASE (TRANS)
  CASE ('N', 'n')
    CALL CGETRS('C', N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS; RETURN
    END IF
    CALL CGEMM('N', 'C', N, N, NRHS, (-1.0e0, 0.0e0), BDB, LDB, X, LDX, (0.0e0, 0.0e0), ADB, LDAF)

  CASE ('T', 't')
    DO J = 1, NRHS
      DO I = 1, N
        BDB(I, J) = CONJG(BDB(I, J))
      END DO
    END DO
    CALL CGETRS('N', N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS; RETURN
    END IF
    DO J = 1, NRHS
      DO I = 1, N
        BDB(I, J) = CONJG(BDB(I, J))
      END DO
    END DO
    CALL CGEMM('N', 'C', N, N, NRHS, (-1.0e0, 0.0e0), X, LDX, BDB, LDB, (0.0e0, 0.0e0), ADB, LDAF)
    DO J = 1, N
      DO I = 1, N
        ADB(I, J) = CONJG(ADB(I, J))
      END DO
    END DO

  CASE ('C', 'c')
    CALL CGETRS('N', N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS; RETURN
    END IF
    CALL CGEMM('N', 'C', N, N, NRHS, (-1.0e0, 0.0e0), X, LDX, BDB, LDB, (0.0e0, 0.0e0), ADB, LDAF)

  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT
END SUBROUTINE CGESVX_B
