!  ZGESVX_BV: Vector reverse — one multi-RHS ZGETRS, then ZGEMM per direction.
!
!  =====================================================================
SUBROUTINE ZGESVX_BV(TRANS, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX*16, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX*16, INTENT(OUT) :: adb(NDIR, LDAF, N)
  COMPLEX*16, INTENT(INOUT) :: bdb(NDIR, LDB, NRHS)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), zero = (0.0d0, 0.0d0)
  INTEGER :: IDIR, INFO_RS, I, J
  COMPLEX*16, ALLOCATABLE :: BTMP(:, :), ATMP(:, :)

  EXTERNAL :: ZGETRS, ZGEMM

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
      CALL ZGETRS('C', N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO_RS)
      IF (INFO_RS /= 0) THEN
        INFO = INFO_RS; DEALLOCATE(BTMP, ATMP); RETURN
      END IF
      DO J = 1, NRHS
        DO I = 1, N
          bdb(IDIR, I, J) = BTMP(I, J)
        END DO
      END DO
      CALL ZGEMM('N', 'C', N, N, NRHS, neg_one, BTMP, LDB, X, LDX, zero, ATMP, LDAF)

    CASE ('T', 't')
      DO J = 1, NRHS
        DO I = 1, N
          BTMP(I, J) = DCONJG(BTMP(I, J))
        END DO
      END DO
      CALL ZGETRS('N', N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO_RS)
      IF (INFO_RS /= 0) THEN
        INFO = INFO_RS; DEALLOCATE(BTMP, ATMP); RETURN
      END IF
      DO J = 1, NRHS
        DO I = 1, N
          BTMP(I, J) = DCONJG(BTMP(I, J))
        END DO
      END DO
      DO J = 1, NRHS
        DO I = 1, N
          bdb(IDIR, I, J) = BTMP(I, J)
        END DO
      END DO
      CALL ZGEMM('N', 'C', N, N, NRHS, neg_one, X, LDX, BTMP, LDB, zero, ATMP, LDAF)
      DO J = 1, N
        DO I = 1, N
          ATMP(I, J) = DCONJG(ATMP(I, J))
        END DO
      END DO

    CASE ('C', 'c')
      CALL ZGETRS('N', N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO_RS)
      IF (INFO_RS /= 0) THEN
        INFO = INFO_RS; DEALLOCATE(BTMP, ATMP); RETURN
      END IF
      DO J = 1, NRHS
        DO I = 1, N
          bdb(IDIR, I, J) = BTMP(I, J)
        END DO
      END DO
      CALL ZGEMM('N', 'C', N, N, NRHS, neg_one, X, LDX, BTMP, LDB, zero, ATMP, LDAF)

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
END SUBROUTINE ZGESVX_BV
