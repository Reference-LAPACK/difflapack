!  ZGESVX_BV: Vector reverse — one transposed multi-RHS ZGETRS, then ZGEMM per direction.
!
!  =====================================================================
SUBROUTINE ZGESVX_BV(TRANS, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE COMPLEX, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE COMPLEX, INTENT(OUT) :: adb(NDIR, LDAF, N)
  DOUBLE COMPLEX, INTENT(INOUT) :: bdb(NDIR, LDB, NRHS)

  CHARACTER(1) :: TS
  INTEGER :: IDIR, INFO_RS, I, J
  DOUBLE COMPLEX, ALLOCATABLE :: BTMP(:, :), ATMP(:, :)

  EXTERNAL :: ZGETRS, ZGEMM

  INFO = 0
  IF (TRANS == 'N' .or. TRANS == 'n') THEN
    TS = 'C'
  ELSE
    TS = 'N'
  END IF

  DO IDIR = 1, NDIR
    ALLOCATE(BTMP(LDB, NRHS), ATMP(LDAF, N))
    DO J = 1, NRHS
      DO I = 1, N
        BTMP(I, J) = bdb(IDIR, I, J)
      END DO
    END DO
    CALL ZGETRS(TS, N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO_RS)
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
      CALL ZGEMM('N', 'C', N, N, NRHS, (-1.0d0,0.0d0), BTMP, LDB, X, LDX, (0.0d0,0.0d0), ATMP, LDAF)
    CASE ('T', 't', 'C', 'c')
      CALL ZGEMM('N', 'C', N, N, NRHS, (-1.0d0,0.0d0), X, LDX, BTMP, LDB, (0.0d0,0.0d0), ATMP, LDAF)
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
