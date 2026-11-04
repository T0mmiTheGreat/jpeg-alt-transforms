#include <stddef.h>
#include <assert.h>
#include <stdint.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "imgproc.h"
#include "coeffs.h"

void dequantize_block(struct int_block *int_block, struct flt_block *flt_block, struct qtable *qtable)
{
	assert(int_block != NULL);
	assert(flt_block != NULL);
	assert(qtable != NULL);

	for (int j = 0; j < 64; ++j) {
		flt_block->c[j] = (float)(int_block->c[j] * (int32_t)qtable->Q[j]);
	}
}

void quantize_block(struct int_block *int_block, struct flt_block *flt_block, struct qtable *qtable)
{
	assert(int_block != NULL);
	assert(flt_block != NULL);
	assert(qtable != NULL);

	for (int j = 0; j < 64; ++j) {
		int_block->c[j] = (int32_t)roundf(flt_block->c[j] / (float)qtable->Q[j]);
	}
}

int dequantize(struct context *context)
{
	assert(context != NULL);

	for (int i = 0; i < 256; ++i) {
		if (context->component[i].int_buffer != NULL) {
			printf("Dequantizing component %i...\n", i);

			size_t blocks = context->component[i].b_x * context->component[i].b_y;

			uint8_t Tq = context->component[i].Tq;
			struct qtable *qtable = &context->qtable[Tq];

			// for each block, for each coefficient, c[] *= Q[]
			for (size_t b = 0; b < blocks; ++b) {
				struct int_block *int_block = &context->component[i].int_buffer[b];
				struct flt_block *flt_block = &context->component[i].flt_buffer[b];

				dequantize_block(int_block, flt_block, qtable);
			}
		}
	}

	return RET_SUCCESS;
}

int quantize(struct context *context)
{
	assert(context != NULL);

	for (int i = 0; i < 256; ++i) {
		if (context->component[i].int_buffer != NULL) {
			printf("Quantizing component %i...\n", i);

			size_t blocks = context->component[i].b_x * context->component[i].b_y;

			uint8_t Tq = context->component[i].Tq;
			struct qtable *qtable = &context->qtable[Tq];

			// for each block, for each coefficient, c[] *= Q[]
			for (size_t b = 0; b < blocks; ++b) {
				struct int_block *int_block = &context->component[i].int_buffer[b];
				struct flt_block *flt_block = &context->component[i].flt_buffer[b];

				quantize_block(int_block, flt_block, qtable);
			}
		}
	}

	return RET_SUCCESS;
}

static float C(int u)
{
	if (u == 0) {
		return 1.f / sqrtf(2.f);
	}

	return 1.f;
}

static float casf(float x)
{
	return cosf(x) + sinf(x);
}

float lut[8][8];

void init_lut_dct(void)
{
	for (int x = 0; x < 8; ++x) {
		for (int u = 0; u < 8; ++u) {
			lut[x][u] = 0.5f * C(u) * cosf((2 * x + 1) * u * M_PI / 16);
		}
	}
}

void init_lut_dcht(void)
{
	static const float dcht_lut[8][8] = {
		{0.35355,  -0.54006, 0.54006,  -0.43082, 0.28204,  -0.14979, 0.06155,  -0.01707},
		{0.35355,  -0.38576, 0.07715,  0.30773,  -0.52378, 0.49215,  -0.30773, 0.11949},
		{0.35355,  -0.23146, -0.23146, 0.43082,  -0.12087, -0.36377, 0.55391,  -0.35846},
		{0.35355,  -0.07715, -0.38576, 0.18464,  0.36262,  -0.32097, -0.30773, 0.59744},
		{0.35355,  0.07715,  -0.38576, -0.18464, 0.36262,  0.32097,  -0.30773, -0.59744},
		{0.35355,  0.23146,  -0.23146, -0.43082, -0.12087, 0.36377,  0.55391,  0.35846},
		{0.35355,  0.38576,  0.07715,  -0.30773, -0.52378, -0.49215, -0.30773, -0.11949},
		{0.35355,  0.54006,  0.54006,  0.43082,  0.28204,  0.14979,  0.06155,  0.01707}
	};

	for (int x = 0; x < 8; ++x) {
		for (int u = 0; u < 8; ++u) {
			lut[x][u] = dcht_lut[x][u];
		}
	}
}

void init_lut_wht(void)
{
	static const int coef_map[8][8] = {
		{0, 0, 0, 0, 0, 0, 0, 0},
		{0, 0, 0, 0, 1, 1, 1, 1},
		{0, 0, 1, 1, 0, 0, 1, 1},
		{0, 0, 1, 1, 1, 1, 0, 0},
		{0, 1, 0, 1, 0, 1, 0, 0},
		{0, 1, 0, 1, 1, 0, 1, 1},
		{0, 1, 1, 0, 0, 1, 1, 0},
		{0, 1, 1, 0, 1, 0, 0, 1}
	};
	static const float coef_dict[2] = {0.35355f, -0.35355f};

	for (int x = 0; x < 8; ++x) {
		for (int u = 0; u < 8; ++u) {
			lut[x][u] = coef_dict[coef_map[x][u]];
		}
	}
}

void init_lut_dht(int inverse)
{
	static const int coef_idxs[8] = {0, 1, 7, 2, 6, 5, 3, 4};

	for (int x = 0; x < 8; ++x) {
		for (int u = 0; u < 8; ++u) {
			int coef_idx = coef_idxs[u];
			lut[x][u] = casf(2.f * coef_idx * M_PI * x / 8.f);
			if (inverse) lut[x][u] /= 8;
		}
	}
}

void inv_lut_transform1(const float in[8], float out[8], size_t stride)
{
	for (int x = 0; x < 8; ++x) {
		float s = 0.f;

		for (int u = 0; u < 8; ++u) {
			s += in[u * stride] * lut[x][u];
		}

		out[x * stride] = s;
	}
}

void fwd_lut_transform1(const float in[8], float out[8], size_t stride)
{
	for (int u = 0; u < 8; ++u) {
		float s = 0.f;

		for (int x = 0; x < 8; ++x) {
			s += in[x * stride] * lut[x][u];
		}

		out[u * stride] = s;
	}
}

void inv_lut_transform(struct flt_block *flt_block)
{
	struct flt_block b;

	for (int y = 0; y < 8; ++y) {
		inv_lut_transform1(&flt_block->c[y * 8], &b.c[y * 8], 1);
	}

	for (int x = 0; x < 8; ++x) {
		inv_lut_transform1(&b.c[x], &flt_block->c[x], 8);
	}
}

void fwd_lut_transform(struct flt_block *flt_block)
{
	struct flt_block b;

	for (int y = 0; y < 8; ++y) {
		fwd_lut_transform1(&flt_block->c[y * 8], &b.c[y * 8], 1);
	}

	for (int x = 0; x < 8; ++x) {
		fwd_lut_transform1(&b.c[x], &flt_block->c[x], 8);
	}
}

int inverse_lut_transform(struct context *context)
{
	assert(context != NULL);

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		if (context->component[i].int_buffer != NULL) {
			printf("IDCT on component %i...\n", i);

			size_t blocks = context->component[i].b_x * context->component[i].b_y;

			for (size_t b = 0; b < blocks; ++b) {
				struct flt_block *flt_block = &context->component[i].flt_buffer[b];

				inv_lut_transform(flt_block);

				// level shift
				for (int j = 0; j < 64; ++j) {
					flt_block->c[j] += shift;
				}
			}
		}
	}

	return RET_SUCCESS;
}

int forward_lut_transform(struct context *context)
{
	assert(context != NULL);

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		if (context->component[i].int_buffer != NULL) {
			printf("FDCT on component %i...\n", i);

			size_t blocks = context->component[i].b_x * context->component[i].b_y;

			for (size_t b = 0; b < blocks; ++b) {
				struct flt_block *flt_block = &context->component[i].flt_buffer[b];

				// level shift
				for (int j = 0; j < 64; ++j) {
					flt_block->c[j] -= shift;
				}

				fwd_lut_transform(flt_block);
			}
		}
	}

	return RET_SUCCESS;
}

int inverse_dct(struct context *context)
{
	init_lut_dct();
	return inverse_lut_transform(context);
}

int forward_dct(struct context *context)
{
	init_lut_dct();
	return forward_lut_transform(context);
}

int inverse_dcht(struct context *context)
{
	init_lut_dcht();
	return inverse_lut_transform(context);
}

int forward_dcht(struct context *context)
{
	init_lut_dcht();
	return forward_lut_transform(context);
}

int inverse_wht(struct context *context)
{
	init_lut_wht();
	return inverse_lut_transform(context);
}

int forward_wht(struct context *context)
{
	init_lut_wht();
	return forward_lut_transform(context);
}

int inverse_dht(struct context *context)
{
	init_lut_dht(1);
	return inverse_lut_transform(context);
}

int forward_dht(struct context *context)
{
	init_lut_dht(0);
	return forward_lut_transform(context);
}

/* convert floating-point blocks to frame buffers (for each component) */
int conv_blocks_to_frame(struct context *context)
{
	assert(context != NULL);

	for (int i = 0; i < 256; ++i) {
		if (context->component[i].frame_buffer != NULL) {
			printf("converting component %i...\n", i);

			float *buffer = context->component[i].frame_buffer;

			size_t b_x = context->component[i].b_x;
			size_t b_y = context->component[i].b_y;

			for (size_t y = 0; y < b_y; ++y) {
				for (size_t x = 0; x < b_x; ++x) {
					/* copy from... */
					struct flt_block *flt_block = &context->component[i].flt_buffer[y * b_x + x];

					for (int v = 0; v < 8; ++v) {
						for (int u = 0; u < 8; ++u) {
							buffer[y * b_x * 8 * 8 + v * b_x * 8 + x * 8 + u] = flt_block->c[v * 8 + u];
						}
					}
				}
			}
		}
	}

	return RET_SUCCESS;
}

int conv_frame_to_blocks(struct context *context)
{
	assert(context != NULL);

	for (int i = 0; i < 256; ++i) {
		if (context->component[i].frame_buffer != NULL) {
			printf("converting component %i...\n", i);

			float *buffer = context->component[i].frame_buffer;

			size_t b_x = context->component[i].b_x;
			size_t b_y = context->component[i].b_y;

			for (size_t y = 0; y < b_y; ++y) {
				for (size_t x = 0; x < b_x; ++x) {
					/* copy to... */
					struct flt_block *flt_block = &context->component[i].flt_buffer[y * b_x + x];

					for (int v = 0; v < 8; ++v) {
						for (int u = 0; u < 8; ++u) {
							flt_block->c[v * 8 + u] = buffer[y * b_x * 8 * 8 + v * b_x * 8 + x * 8 + u];
						}
					}
				}
			}
		}
	}

	return RET_SUCCESS;
}
