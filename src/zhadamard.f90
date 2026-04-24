!  ZHADAMARD: Element-wise (Hadamard) product for complex*16 matrices
!
!  Computes C := alpha * A ⊙ B + beta * C
!  where ⊙ denotes element-wise multiplication
!
!  =====================================================================
SUBROUTINE ZHADAMARD(TRANSA, TRANSB, M, N, ALPHA, A, LDA, B, LDB, BETA, C, LDC)
  IMPLICIT NONE

  ! Scalar Arguments
  COMPLEX*16 ALPHA, BETA
  INTEGER LDA, LDB, LDC, M, N
  CHARACTER TRANSA, TRANSB

  ! Array Arguments
  COMPLEX*16 A(LDA,*), B(LDB,*), C(LDC,*)

  ! External Functions
  LOGICAL LSAME
  EXTERNAL LSAME

  ! Local Scalars
  COMPLEX*16 TEMP
  INTEGER I, INFO, J, NCOLA, NROWA, NROWB
  LOGICAL NOTA, NOTB

  ! Parameters
  COMPLEX*16 ONE, ZERO
  PARAMETER (ONE=(1.0D+0,0.0D+0), ZERO=(0.0D+0,0.0D+0))

  ! Set NOTA and NOTB
  NOTA = LSAME(TRANSA,'N')
  NOTB = LSAME(TRANSB,'N')
  IF (NOTA) THEN
    NROWA = M
    NCOLA = N
  ELSE
    NROWA = N
    NCOLA = M
  END IF
  IF (NOTB) THEN
    NROWB = M
  ELSE
    NROWB = N
  END IF

  ! Test the input parameters
  INFO = 0
  IF ((.NOT.NOTA) .AND. (.NOT.LSAME(TRANSA,'C')) .AND. &
      (.NOT.LSAME(TRANSA,'T'))) THEN
    INFO = 1
  ELSE IF ((.NOT.NOTB) .AND. (.NOT.LSAME(TRANSB,'C')) .AND. &
           (.NOT.LSAME(TRANSB,'T'))) THEN
    INFO = 2
  ELSE IF (M.LT.0) THEN
    INFO = 3
  ELSE IF (N.LT.0) THEN
    INFO = 4
  ELSE IF (LDA.LT.MAX(1,NROWA)) THEN
    INFO = 8
  ELSE IF (LDB.LT.MAX(1,NROWB)) THEN
    INFO = 10
  ELSE IF (LDC.LT.MAX(1,M)) THEN
    INFO = 13
  END IF
  IF (INFO.NE.0) THEN
    CALL XERBLA('ZHADAMARD', INFO)
    RETURN
  END IF

  ! Quick return if possible
  IF ((M.EQ.0) .OR. (N.EQ.0) .OR. &
      ((ALPHA.EQ.ZERO) .AND. (BETA.EQ.ONE))) RETURN

  ! Handle alpha = zero case
  IF (ALPHA.EQ.ZERO) THEN
    IF (BETA.EQ.ZERO) THEN
      DO J = 1, N
        DO I = 1, M
          C(I,J) = ZERO
        END DO
      END DO
    ELSE
      DO J = 1, N
        DO I = 1, M
          C(I,J) = BETA*C(I,J)
        END DO
      END DO
    END IF
    RETURN
  END IF

  ! Start the operations
  IF (NOTB) THEN
    IF (NOTA) THEN
      ! C := alpha*A⊙B + beta*C
      DO J = 1, N
        IF (BETA.EQ.ZERO) THEN
          DO I = 1, M
            C(I,J) = ZERO
          END DO
        ELSE IF (BETA.NE.ONE) THEN
          DO I = 1, M
            C(I,J) = BETA*C(I,J)
          END DO
        END IF
        DO I = 1, M
          C(I,J) = ALPHA*A(I,J)*B(I,J)
        END DO
      END DO
    ELSE
      ! C := alpha*A^T⊙B + beta*C (or A^H⊙B)
      DO J = 1, N
        DO I = 1, M
          IF (LSAME(TRANSA,'C')) THEN
            TEMP = ALPHA*CONJG(A(J,I))*B(I,J)
          ELSE
            TEMP = ALPHA*A(J,I)*B(I,J)
          END IF
          IF (BETA.EQ.ZERO) THEN
            C(I,J) = TEMP
          ELSE
            C(I,J) = TEMP + BETA*C(I,J)
          END IF
        END DO
      END DO
    END IF
  ELSE
    IF (NOTA) THEN
      ! C := alpha*A⊙B^T + beta*C (or A⊙B^H)
      DO J = 1, N
        IF (BETA.EQ.ZERO) THEN
          DO I = 1, M
            C(I,J) = ZERO
          END DO
        ELSE IF (BETA.NE.ONE) THEN
          DO I = 1, M
            C(I,J) = BETA*C(I,J)
          END DO
        END IF
        DO I = 1, M
          IF (LSAME(TRANSB,'C')) THEN
            C(I,J) = C(I,J) + ALPHA*A(I,J)*CONJG(B(J,I))
          ELSE
            C(I,J) = C(I,J) + ALPHA*A(I,J)*B(J,I)
          END IF
        END DO
      END DO
    ELSE
      ! C := alpha*A^T⊙B^T + beta*C
      DO J = 1, N
        DO I = 1, M
          IF (LSAME(TRANSA,'C')) THEN
            IF (LSAME(TRANSB,'C')) THEN
              TEMP = CONJG(A(J,I))*CONJG(B(J,I))
            ELSE
              TEMP = CONJG(A(J,I))*B(J,I)
            END IF
          ELSE
            IF (LSAME(TRANSB,'C')) THEN
              TEMP = A(J,I)*CONJG(B(J,I))
            ELSE
              TEMP = A(J,I)*B(J,I)
            END IF
          END IF
          IF (BETA.EQ.ZERO) THEN
            C(I,J) = ALPHA*TEMP
          ELSE
            C(I,J) = ALPHA*TEMP + BETA*C(I,J)
          END IF
        END DO
      END DO
    END IF
  END IF

  RETURN
END SUBROUTINE ZHADAMARD


