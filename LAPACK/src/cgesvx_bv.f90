!  CGESVX_BV: Vector reverse -- one multi-RHS CGETRS, then CGEMM per direction.
!
!  =====================================================================
SUBROUTINE CGESVX_BV(TRANS, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX, INTENT(OUT) :: adb(NDIR, LDAF, N)
  COMPLEX, INTENT(INOUT) :: bdb(NDIR, LDB, NRHS)

  INTEGER :: IDIR, INFO_RS, I, J
  COMPLEX, ALLOCATABLE :: BTMP(:, :), ATMP(:, :)

  EXTERNAL :: CGETRS, CGEMM

  INFO = 0

  DO IDIR = 1, NDIR
    ALLOCATE(BTMP(LDB, NRHS), ATMP(LDAF, N))
    DO J = 1, NRHS
      DO I = 1, N
        BTMP(I, J) = bdb(IDIR, I, J)
      END DO
    END DO

    SELECT CASE (TRANS)
    CASE ('N', 'n')
      CALL CGETRS('C', N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO_RS)
      IF (INFO_RS /= 0) THEN
        INFO = INFO_RS; DEALLOCATE(BTMP, ATMP); RETURN
      END IF
      DO J = 1, NRHS
        DO I = 1, N
          bdb(IDIR, I, J) = BTMP(I, J)
        END DO
      END DO
      CALL CGEMM('N', 'C', N, N, NRHS, (-1.0e0, 0.0e0), BTMP, LDB, X, LDX, (0.0e0, 0.0e0), ATMP, LDAF)

    CASE ('T', 't')
      DO J = 1, NRHS
        DO I = 1, N
          BTMP(I, J) = CONJG(BTMP(I, J))
        END DO
      END DO
      CALL CGETRS('N', N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO_RS)
      IF (INFO_RS /= 0) THEN
        INFO = INFO_RS; DEALLOCATE(BTMP, ATMP); RETURN
      END IF
      DO J = 1, NRHS
        DO I = 1, N
          BTMP(I, J) = CONJG(BTMP(I, J))
        END DO
      END DO
      DO J = 1, NRHS
        DO I = 1, N
          bdb(IDIR, I, J) = BTMP(I, J)
        END DO
      END DO
      CALL CGEMM('N', 'C', N, N, NRHS, (-1.0e0, 0.0e0), X, LDX, BTMP, LDB, (0.0e0, 0.0e0), ATMP, LDAF)
      DO J = 1, N
        DO I = 1, N
          ATMP(I, J) = CONJG(ATMP(I, J))
        END DO
      END DO

    CASE ('C', 'c')
      CALL CGETRS('N', N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO_RS)
      IF (INFO_RS /= 0) THEN
        INFO = INFO_RS; DEALLOCATE(BTMP, ATMP); RETURN
      END IF
      DO J = 1, NRHS
        DO I = 1, N
          bdb(IDIR, I, J) = BTMP(I, J)
        END DO
      END DO
      CALL CGEMM('N', 'C', N, N, NRHS, (-1.0e0, 0.0e0), X, LDX, BTMP, LDB, (0.0e0, 0.0e0), ATMP, LDAF)

    CASE DEFAULT
      INFO = -1
      DEALLOCATE(BTMP, ATMP)
      RETURN
    END SELECT

    DO J = 1, N
      DO I = 1, N
        adb(IDIR, I, J) = ATMP(I, J)
      END DO
    END DO
    DEALLOCATE(BTMP, ATMP)
  END DO
END SUBROUTINE CGESVX_BV
