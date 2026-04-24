!  CGTSVX_BV
!  =====================================================================
SUBROUTINE CGTSVX_BV(TRANS, N, NRHS, DLF, DF, DUF, DU2, IPIV, X, BDB, LDX, LDB, DDL, DD, DDU, NDIR, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB, NDIR
  INTEGER, INTENT(IN) :: IPIV(*)
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX, INTENT(IN) :: DLF(*), DF(*), DUF(*), DU2(*), X(LDX, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX, INTENT(OUT) :: DDL(NDIR, MAX(1, N - 1)), dd(NDIR, N), DDU(NDIR, MAX(1, N - 1))
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX, INTENT(INOUT) :: bdb(NDIR, LDB, NRHS)

  CHARACTER(1) :: TS
  INTEGER :: I, J, K, IDIR, NM1, INFO_RS
  COMPLEX, ALLOCATABLE :: BTMP(:, :)

  EXTERNAL :: CGTTRS

  INFO = 0
  NM1 = N - 1
  IF (TRANS == 'N' .OR. TRANS == 'n') THEN
    TS = 'C'
  ELSE IF (TRANS == 'C' .OR. TRANS == 'c') THEN
    TS = 'N'
  ELSE
    TS = 'T'
  END IF

  DO IDIR = 1, NDIR
    ALLOCATE(BTMP(LDB, NRHS))
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = bdb(IDIR, I, K)
      END DO
    END DO
    CALL CGTTRS(TS, N, NRHS, DLF, DF, DUF, DU2, IPIV, BTMP, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS
      DEALLOCATE(BTMP)
      RETURN
    END IF
    DO K = 1, NRHS
      DO I = 1, N
        bdb(IDIR, I, K) = BTMP(I, K)
      END DO
    END DO

    DO I = 1, N
      dd(IDIR, I) = (0.0e0, 0.0e0)
      DO K = 1, NRHS
        dd(IDIR, I) = dd(IDIR, I) - BTMP(I, K) * CONJG(X(I, K))
      END DO
    END DO
    IF (NM1 >= 1) THEN
      DO J = 1, NM1
        DDL(IDIR, J) = (0.0e0, 0.0e0)
        DDU(IDIR, J) = (0.0e0, 0.0e0)
        DO K = 1, NRHS
          DDL(IDIR, J) = DDL(IDIR, J) - BTMP(J + 1, K) * CONJG(X(J, K))
          DDU(IDIR, J) = DDU(IDIR, J) - BTMP(J, K) * CONJG(X(J + 1, K))
        END DO
      END DO
    END IF
    DEALLOCATE(BTMP)
  END DO
END SUBROUTINE CGTSVX_BV
