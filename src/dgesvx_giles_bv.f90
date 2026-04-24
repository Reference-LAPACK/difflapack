!  DGESVX_BV: Vector reverse — one transposed multi-RHS DGETRS, then DGEMM per direction.
!
!  =====================================================================
SUBROUTINE DGESVX_BV(TRANS, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(OUT) :: adb(NDIR, LDAF, N)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(NDIR, LDB, NRHS)

  CHARACTER(1) :: TS
  INTEGER :: IDIR, INFO_RS, I, J
  DOUBLE PRECISION, ALLOCATABLE :: BTMP(:, :), ATMP(:, :)

  EXTERNAL :: DGETRS, DGEMM

  INFO = 0
  IF (TRANS == 'T' .or. TRANS == 't') THEN
    TS = 'N'
  ELSE IF (TRANS == 'N' .or. TRANS == 'n') THEN
    TS = 'T'
  ELSE
    TS = 'C'
  END IF

  DO IDIR = 1, NDIR
    ALLOCATE(BTMP(LDB, NRHS), ATMP(LDAF, N))
    DO J = 1, NRHS
      DO I = 1, N
        BTMP(I, J) = bdb(IDIR, I, J)
      END DO
    END DO
    CALL DGETRS(TS, N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO_RS)
    INFO = INFO_RS
    IF (INFO /= 0) THEN
      DEALLOCATE(BTMP, ATMP)
      RETURN
    END IF
    DO J = 1, NRHS
      DO I = 1, N
        bdb(IDIR, I, J) = BTMP(I, J)
      END DO
    END DO

    SELECT CASE (TRANS)
    CASE ('N', 'n')
      CALL DGEMM('N', 'T', N, N, NRHS, -1.0d0, BTMP, LDB, X, LDX, 0.0d0, ATMP, LDAF)
    CASE ('T', 't')
      CALL DGEMM('N', 'T', N, N, NRHS, -1.0d0, X, LDX, BTMP, LDB, 0.0d0, ATMP, LDAF)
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
END SUBROUTINE DGESVX_BV
