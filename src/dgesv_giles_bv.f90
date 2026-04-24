!  DGESV_BV: Vector reverse (batch cotangents, ndir). One primal state (LU in A, solution X in B).
!
!  Same mathematics as **ndir** independent calls to **DGESV_B**, but structured like **DGESV_DV**:
!  one multi-RHS triangular solve instead of **ndir** separate solves, then one **DGEMM** per
!  direction for **A_bar** (no **DGESV** anywhere — same core ops as **DGESV_B**: **DGETRS** +
!  **DGEMM**).
!
!  Cotangent **X_bar** for direction **idir** lives in **bdb(idir, :, :)**.  In memory, slices
!  **(:, j, idir)** are **ldb**-strided columns; stacking directions after columns matches a single
!  matrix with **nrhs * ndir** contiguous RHS columns (column-major), so **DGETRS('T', n, nrhs*ndir,
!  ...)** can replace **ndir** calls with **nrhs** RHS each.
!
!  On exit, **bdb(idir, :, :)** is **B_bar** and **adb(idir, :, :)** is **A_bar** for that direction.
!
!  =====================================================================
SUBROUTINE DGESV_BV(n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(OUT) :: adb(ndir, lda, n)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: idir, info_rs, i, j
  DOUBLE PRECISION, ALLOCATABLE :: btmp(:, :), atmp(:, :)

  EXTERNAL :: DGETRS, DGEMM

  info = 0

  ! A_bar_idir = - B_bar_idir * X^T  (X is primal solution still in B).
  DO idir = 1, ndir
    ! Solve per direction (dir-first slices are not contiguous).
    ALLOCATE(btmp(ldb, nrhs))
    DO j = 1, nrhs
      DO i = 1, n
        btmp(i, j) = bdb(idir, i, j)
      END DO
    END DO
    CALL DGETRS('T', n, nrhs, a, lda, ipiv, btmp, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      DEALLOCATE(btmp)
      RETURN
    END IF
    DO j = 1, nrhs
      DO i = 1, n
        bdb(idir, i, j) = btmp(i, j)
      END DO
    END DO
    ALLOCATE(atmp(lda, n))
    CALL DGEMM('N', 'T', n, n, nrhs, -1.0d0, btmp, ldb, b, ldb, 0.0d0, atmp, lda)
    DO j = 1, n
      DO i = 1, n
        adb(idir, i, j) = atmp(i, j)
      END DO
    END DO
    DEALLOCATE(btmp)
    DEALLOCATE(atmp)
  END DO

END SUBROUTINE DGESV_BV
