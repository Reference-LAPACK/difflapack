!  DGELSY_DV: Vector forward-mode tangent for DGELSY.
!
!  One primal DGELSY + one DGESVD, then per-direction derivative.
!  AD(ndir, lda, n), BD(ndir, ldb, nrhs).
!
!  =====================================================================
SUBROUTINE DGELSY_DV(m, n, nrhs, a, ad, lda, b, bd, ldb, jpvt, rcond, rank, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: rank, info
  DOUBLE PRECISION, INTENT(IN) :: rcond
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(ndir, lda, n)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ndir, ldb, nrhs)
  INTEGER, INTENT(INOUT) :: jpvt(*)

  INTEGER :: k, r, i, j, idir, lwk, lwk_sy, info_sv
  DOUBLE PRECISION :: wq(1)
  DOUBLE PRECISION, ALLOCATABLE :: work(:), a_save(:,:), b_save(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: u(:,:), vt(:,:), s(:)
  DOUBLE PRECISION, ALLOCATABLE :: resid(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: ad_dir(:,:), bd_dir(:,:), rhs(:,:), tmp(:,:)

  EXTERNAL :: DGELSY, DGESVD, DGEMM

  info = 0
  k = MIN(m, n)

  ALLOCATE(a_save(lda, n), b_save(ldb, nrhs))
  DO j = 1, n
    DO i = 1, m
      a_save(i, j) = a(i, j)
    END DO
  END DO
  DO j = 1, nrhs
    DO i = 1, m
      b_save(i, j) = b(i, j)
    END DO
  END DO

  ! Run primal via DGELSY
  CALL DGELSY(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, wq, -1, info)
  IF (info /= 0) THEN
    DEALLOCATE(a_save, b_save)
    RETURN
  END IF
  lwk_sy = MAX(1, INT(wq(1)))
  ALLOCATE(work(lwk_sy))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL DGELSY(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwk_sy, info)
  DEALLOCATE(work)
  IF (info /= 0) THEN
    DEALLOCATE(a_save, b_save)
    RETURN
  END IF
  r = rank

  IF (r == 0) THEN
    DO j = 1, nrhs
      DO i = 1, MAX(m, n)
        b(i, j) = 0.0d0
      END DO
    END DO
    DO idir = 1, ndir
      DO j = 1, nrhs
        DO i = 1, MAX(m, n)
          bd(idir, i, j) = 0.0d0
        END DO
      END DO
    END DO
    DEALLOCATE(a_save, b_save)
    RETURN
  END IF

  ! Compute SVD of A_orig
  ALLOCATE(u(m, k), vt(k, n), s(k))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL DGESVD('S', 'S', m, n, a, lda, s, u, m, vt, k, wq, -1, info_sv)
  lwk = MAX(1, INT(wq(1)))
  ALLOCATE(work(lwk))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL DGESVD('S', 'S', m, n, a, lda, s, u, m, vt, k, work, lwk, info_sv)
  DEALLOCATE(work)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(a_save, b_save, u, vt, s)
    RETURN
  END IF

  ! Compute residual
  ALLOCATE(resid(m, nrhs))
  DO j = 1, nrhs
    DO i = 1, m
      resid(i, j) = b_save(i, j)
    END DO
  END DO
  CALL DGEMM('N', 'N', m, nrhs, n, -1.0d0, a_save, lda, b, ldb, 1.0d0, resid, m)

  DEALLOCATE(b_save)

  ! Loop over directions
  ALLOCATE(ad_dir(lda, n), bd_dir(ldb, nrhs), rhs(n, nrhs), tmp(r, nrhs))

  DO idir = 1, ndir
    DO j = 1, n
      DO i = 1, m
        ad_dir(i, j) = ad(idir, i, j)
      END DO
    END DO
    DO j = 1, nrhs
      DO i = 1, m
        bd_dir(i, j) = bd(idir, i, j)
      END DO
    END DO

    ! bd_dir = dB - dA * X
    CALL DGEMM('N', 'N', m, nrhs, n, -1.0d0, ad_dir, lda, b, ldb, 1.0d0, bd_dir, ldb)

    ! rhs = A_orig^T * bd_dir + dA^T * resid
    CALL DGEMM('T', 'N', n, nrhs, m, 1.0d0, a_save, lda, bd_dir, ldb, 0.0d0, rhs, n)
    CALL DGEMM('T', 'N', n, nrhs, m, 1.0d0, ad_dir, lda, resid, m, 1.0d0, rhs, n)

    ! dX = V_r * S_r^{-2} * V_r^T * rhs
    CALL DGEMM('N', 'N', r, nrhs, n, 1.0d0, vt, k, rhs, n, 0.0d0, tmp, r)
    DO j = 1, nrhs
      DO i = 1, r
        tmp(i, j) = tmp(i, j) / (s(i) * s(i))
      END DO
    END DO
    CALL DGEMM('T', 'N', n, nrhs, r, 1.0d0, vt, k, tmp, r, 0.0d0, bd_dir, ldb)

    ! Store results
    DO j = 1, nrhs
      DO i = 1, n
        bd(idir, i, j) = bd_dir(i, j)
      END DO
      DO i = n + 1, m
        bd(idir, i, j) = 0.0d0
      END DO
    END DO
  END DO

  ! Zero out B(n+1:m,:)
  DO j = 1, nrhs
    DO i = n + 1, m
      b(i, j) = 0.0d0
    END DO
  END DO

  DEALLOCATE(a_save, resid, u, vt, s, ad_dir, bd_dir, rhs, tmp)

END SUBROUTINE DGELSY_DV
