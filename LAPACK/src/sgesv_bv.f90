!  SGESV_BV: Vector reverse (batch cotangents, ndir). One primal state (LU in A, solution X in B).
!
!  Same mathematics as **ndir** independent calls to **SGESV_B**, but structured like **SGESV_DV**:
!  one multi-RHS triangular solve instead of **ndir** separate solves, then one **SGEMM** per
!  direction for **A_bar** (no **SGESV** anywhere — same core ops as **SGESV_B**: **SGETRS** +
!  **SGEMM**).
!
!  Cotangent **X_bar** for direction **idir** lives in **bdb(idir, :, :)**.  In memory, slices
!  **(:, j, idir)** are **ldb**-strided columns; stacking directions after columns matches a single
!  matrix with **nrhs * ndir** contiguous RHS columns (column-major), so **SGETRS('T', n, nrhs*ndir,
!  ...)** can replace **ndir** calls with **nrhs** RHS each.
!
!  On exit, **bdb(idir, :, :)** is **B_bar** and **adb(idir, :, :)** is **A_bar** for that direction.
!
!  =====================================================================
SUBROUTINE SGESV_BV(n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  REAL, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  REAL, INTENT(OUT) :: adb(ndir, lda, n)
  REAL, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: idir, info_rs, i, j
  REAL, ALLOCATABLE :: btmp(:, :), atmp(:, :)

  EXTERNAL :: SGETRS, SGEMM

  info = 0

  DO idir = 1, ndir
    ALLOCATE(btmp(ldb, nrhs), atmp(lda, n))
    DO j = 1, nrhs
      DO i = 1, n
        btmp(i, j) = bdb(idir, i, j)
      END DO
    END DO
    CALL SGETRS('T', n, nrhs, a, lda, ipiv, btmp, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      DEALLOCATE(btmp, atmp)
      RETURN
    END IF
    DO j = 1, nrhs
      DO i = 1, n
        bdb(idir, i, j) = btmp(i, j)
      END DO
    END DO

    CALL SGEMM('N', 'T', n, n, nrhs, -1.0e0, btmp, ldb, b, ldb, 0.0e0, atmp, lda)
    DO j = 1, n
      DO i = 1, n
        adb(idir, i, j) = atmp(i, j)
      END DO
    END DO
    DEALLOCATE(btmp, atmp)
  END DO

END SUBROUTINE SGESV_BV
