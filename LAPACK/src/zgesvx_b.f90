!  ZGESVX_B: Reverse adjoint after ZGESVX (LU in AF, solution in X, not in B).
!
!  =====================================================================
SUBROUTINE ZGESVX_B(TRANS, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX*16, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX*16, INTENT(OUT) :: ADB(LDAF, *)
  COMPLEX*16, INTENT(INOUT) :: BDB(LDB, *)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), zero = (0.0d0, 0.0d0)
  INTEGER :: I, J, INFO_RS

  EXTERNAL :: ZGETRS, ZGEMM

  INFO = 0

  DO J = 1, N
    DO I = 1, N
      ADB(I, J) = (0.0d0, 0.0d0)
    END DO
  END DO

  SELECT CASE (TRANS)
  CASE ('N', 'n')
    CALL ZGETRS('C', N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS; RETURN
    END IF
    CALL ZGEMM('N', 'C', N, N, NRHS, neg_one, BDB, LDB, X, LDX, zero, ADB, LDAF)

  CASE ('T', 't')
    DO J = 1, NRHS
      DO I = 1, N
        BDB(I, J) = DCONJG(BDB(I, J))
      END DO
    END DO
    CALL ZGETRS('N', N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS; RETURN
    END IF
    DO J = 1, NRHS
      DO I = 1, N
        BDB(I, J) = DCONJG(BDB(I, J))
      END DO
    END DO
    CALL ZGEMM('N', 'C', N, N, NRHS, neg_one, X, LDX, BDB, LDB, zero, ADB, LDAF)
    DO J = 1, N
      DO I = 1, N
        ADB(I, J) = DCONJG(ADB(I, J))
      END DO
    END DO

  CASE ('C', 'c')
    CALL ZGETRS('N', N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS; RETURN
    END IF
    CALL ZGEMM('N', 'C', N, N, NRHS, neg_one, X, LDX, BDB, LDB, zero, ADB, LDAF)

  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT
END SUBROUTINE ZGESVX_B
