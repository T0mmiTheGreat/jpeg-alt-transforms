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

static const float g_bell_lut[8] = {
	0.0000001279586f, 0.0007483904532f, 0.0333809600732f, 0.2718346173014f,
	0.7281653826986f, 0.9666190399268f, 0.9992516095468f, 0.9999998720414f
};

// static void init_bell_lut(void)
// {
// 	for (int i = 0; i < 8; i++) {
// 		float x = ((float)i - 3.5f) / 4.f;
// 		g_bell_lut[i] = (1.f + sinf(M_PI_2 * sinf(M_PI_2 * sinf(M_PI_2 * x))));
// 	}
// }

static inline float bell(int i)
{
	assert(-4 <= i && i <= 3);
	return g_bell_lut[i+4];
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

	int err;

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		if (context->component[i].int_buffer != NULL) {
			printf("Inverse transform on component %i...\n", i);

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

	err = conv_blocks_to_frame(context);
	RETURN_IF(err);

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
			printf("Forward transform on component %i...\n", i);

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
	int err = inverse_lut_transform(context);
	RETURN_IF(err);

	return conv_frame_to_blocks(context);
}

int forward_dct(struct context *context)
{
	int err = conv_frame_to_blocks(context);
	RETURN_IF(err);

	init_lut_dct();
	return forward_lut_transform(context);
}

static void ldct_unfold_blocks(struct flt_block *prev, struct flt_block *curr, int stride_x, int stride_y)
{
	float tmp_prev[32];
	float tmp_curr[32];

	for (int y = 0; y < 8; y++) {
		for (int x = 0; x < 4; x++) {
			float bpi = bell(x-4);
			float bmi = bell(3-x);
			float fpi = prev->c[y*stride_y + (4+x)*stride_x];
			float fmi = curr->c[y*stride_y + (3-x)*stride_x];
			tmp_prev[y*4+x] = bpi*fmi + bmi*fpi;
		}
	}

	for (int y = 0; y < 8; y++) {
		for (int x = 0; x < 4; x++) {
			float bpi = bell(x);
			float bmi = bell(-1-x);
			float fpi = curr->c[y*stride_y + x*stride_x];
			float fmi = prev->c[y*stride_y + (7-x)*stride_x];
			tmp_curr[y*4+x] = bpi*fpi + bmi*fmi;
		}
	}

	// copy

	for (int y = 0; y < 8; y++) {
		for (int x = 0; x < 4; x++) {
			prev->c[y*stride_y + (x+4)*stride_x] = tmp_prev[y*4+x];
		}
	}

	for (int y = 0; y < 8; y++) {
		for (int x = 0; x < 4; x++) {
			curr->c[y*stride_y + x*stride_x] = tmp_curr[y*4+x];
		}
	}
}

static void ldct_fold_blocks(struct flt_block *prev, struct flt_block *curr, int stride_x, int stride_y)
{
	float tmp_prev[32];
	float tmp_curr[32];

	// f-(i)
	for (int y = 0; y < 8; y++) {
		for (int x = 0; x < 4; x++) {
			float bpi = bell(x-4);
			float bmi = bell(3-x);
			float fpi = prev->c[y*stride_y + (4+x)*stride_x];
			float fmi = curr->c[y*stride_y + (3-x)*stride_x];
			tmp_prev[y*4+x] = (bpi*fmi - bmi*fpi) / (bpi - bmi);
		}
	}

	// f+(i)
	for (int y = 0; y < 8; y++) {
		for (int x = 0; x < 4; x++) {
			float bpi = bell(x);
			float bmi = bell(-1-x);
			float fpi = curr->c[y*stride_y + x*stride_x];
			float fmi = prev->c[y*stride_y + (7-x)*stride_x];
			tmp_curr[y*4+x] = (bpi*fpi - bmi*fmi) / (bpi - bmi);
		}
	}

	// copy f-(i)
	for (int y = 0; y < 8; y++) {
		for (int x = 0; x < 4; x++) {
			prev->c[y*stride_y + (x+4)*stride_x] = tmp_prev[y*4+x];
		}
	}

	// copy f+(i)
	for (int y = 0; y < 8; y++) {
		for (int x = 0; x < 4; x++) {
			curr->c[y*stride_y + x*stride_x] = tmp_curr[y*4+x];
		}
	}
}

int inverse_ldct(struct context *context)
{
	init_lut_dct();
	int err = inverse_lut_transform(context);
	RETURN_IF(err);

	for (int i = 0; i < 256; ++i) {
		if (context->component[i].int_buffer != NULL) {
			printf("Folding component %i...\n", i);

			size_t b_x = context->component[i].b_x;
			size_t b_y = context->component[i].b_y;
			
			// rows
			for (int y = 0; y < b_y; y++) {
				for (int x = 1; x < b_x; x++) {
					struct flt_block *curr = &context->component[i].flt_buffer[y*b_x + x];
					struct flt_block *prev = curr - 1;
					ldct_unfold_blocks(prev, curr, 1, 8);
				}
			}

			// columns
			for (int y = 1; y < b_y; y++) {
				for (int x = 0; x < b_x; x++) {
					struct flt_block *curr = &context->component[i].flt_buffer[y*b_x + x];
					struct flt_block *prev = curr - b_x;
					ldct_unfold_blocks(prev, curr, 8, 1);
				}
			}
		}
	}

	return conv_frame_to_blocks(context);
}

int forward_ldct(struct context *context)
{
	int err = conv_frame_to_blocks(context);
	RETURN_IF(err);

	for (int i = 0; i < 256; ++i) {
		if (context->component[i].int_buffer != NULL) {
			printf("Folding component %i...\n", i);

			size_t b_x = context->component[i].b_x;
			size_t b_y = context->component[i].b_y;
			
			// rows
			for (int y = 0; y < b_y; y++) {
				for (int x = 1; x < b_x; x++) {
					struct flt_block *curr = &context->component[i].flt_buffer[y*b_x + x];
					struct flt_block *prev = curr - 1;
					ldct_fold_blocks(prev, curr, 1, 8);
				}
			}

			// columns
			for (int y = 1; y < b_y; y++) {
				for (int x = 0; x < b_x; x++) {
					struct flt_block *curr = &context->component[i].flt_buffer[y*b_x + x];
					struct flt_block *prev = curr - b_x;
					ldct_fold_blocks(prev, curr, 8, 1);
				}
			}
		}
	}

	init_lut_dct();
	return forward_lut_transform(context);
}

int inverse_dcht(struct context *context)
{
	init_lut_dcht();
	int err = inverse_lut_transform(context);
	RETURN_IF(err);

	return conv_frame_to_blocks(context);
}

int forward_dcht(struct context *context)
{
	int err = conv_frame_to_blocks(context);
	RETURN_IF(err);

	init_lut_dcht();
	return forward_lut_transform(context);
}

int inverse_wht(struct context *context)
{
	init_lut_wht();
	int err = inverse_lut_transform(context);
	RETURN_IF(err);

	return conv_frame_to_blocks(context);
}

int forward_wht(struct context *context)
{
	int err = conv_frame_to_blocks(context);
	RETURN_IF(err);

	init_lut_wht();
	return forward_lut_transform(context);
}

int inverse_dht(struct context *context)
{
	init_lut_dht(1);
	int err = inverse_lut_transform(context);
	RETURN_IF(err);

	return conv_frame_to_blocks(context);
}

int forward_dht(struct context *context)
{
	int err = conv_frame_to_blocks(context);
	RETURN_IF(err);

	init_lut_dht(0);
	return forward_lut_transform(context);
}

static void lifting_predict(float *buffer, int step, size_t size, float p)
{
	for (size_t i = 0; i < size/2; i++, buffer += 2*step) {
		float pred = *buffer;
		float *curr = buffer + step;
		// if at the last index, succ is the same as pred
		float succ = (i+1 == size/2) ? pred : *(curr + step);
		*curr += p * (pred + succ);
	}
}

static void lifting_update(float *buffer, int step, size_t size, float p)
{
	for (size_t i = 0; i < size/2; i++, buffer += 2*step) {
		float succ = *(buffer + step);
		float *curr = buffer;
		float pred = (i == 0) ? succ : *(buffer - step);
		*curr += p * (pred + succ);
	}
}

static void lifting_scale(float *buffer, int step, size_t size, float p)
{
	for (size_t i = 0; i < size/2; i++, buffer += 2*step) {
		*buffer *= p;
		*(buffer + step) /= -p;
	}
}

static void lifting(float *buffer, int step, size_t size, float p1, float p2, float scale)
{
	lifting_predict(buffer, step, size, p1);
	lifting_update(buffer, step, size, p2);
	if (scale != 1.f) lifting_scale(buffer, step, size, scale);
}

static void undo_lifting_predict(float *buffer, int step, size_t size, float p)
{
	for (size_t i = 0; i < size/2; i++, buffer += 2*step) {
		float pred = *buffer;
		float *curr = buffer + step;
		// if at the last index, succ is the same as pred
		float succ = (i+1 == size/2) ? pred : *(curr + step);
		*curr -= p * (pred + succ);
	}
}

static void undo_lifting_update(float *buffer, int step, size_t size, float p)
{
	for (size_t i = 0; i < size/2; i++, buffer += 2*step) {
		float succ = *(buffer + step);
		float *curr = buffer;
		float pred = (i == 0) ? succ : *(buffer - step);
		*curr -= p * (pred + succ);
	}
}

static void undo_lifting_scale(float *buffer, int step, size_t size, float p)
{
	for (size_t i = 0; i < size/2; i++, buffer += 2*step) {
		*buffer /= p;
		*(buffer + step) *= -p;
	}
}

static void undo_lifting(float *buffer, int step, size_t size, float p1, float p2, float scale)
{
	if (scale != 1.f) undo_lifting_scale(buffer, step, size, scale);
	undo_lifting_update(buffer, step, size, p2);
	undo_lifting_predict(buffer, step, size, p1);
}

static const int INVERSE_CDF_INDEX_MAP[8] = {0, 4, 2, 5, 1, 6, 3, 7};
static const int FORWARD_CDF_INDEX_MAP[8] = {0, 4, 2, 6, 1, 3, 5, 7};

static void cdf_buffer_reorder(float *buffer, const int map[8], int step)
{
	float tmp[8];
	for (int i = 0; i < 8; i++) tmp[i] = buffer[i*step];
	for (int i = 0; i < 8; i++) buffer[i*step] = tmp[map[i]];
}

static void cdf_block_reorder(struct flt_block *flt_block, const int map[8])
{
	for (int y = 0; y < 8; y++) {
		cdf_buffer_reorder(flt_block->c + (y*8), map, 1);
	}
	for (int x = 0; x < 8; x++) {
		cdf_buffer_reorder(flt_block->c + x, map, 8);
	}
}

static const float CDF53_ALPHA = -0.5f;
static const float CDF53_BETA  = 0.25f;
static const float CDF53_SCALE = 1.23f;
static const float CDF97_ALPHA = -1.5861343f;
static const float CDF97_BETA  = -0.052980119f;
static const float CDF97_GAMMA = 0.88291108f;
static const float CDF97_DELTA = 0.44350685f;
static const float CDF97_SCALE = 1.1496044f;

int inverse_cdf53(struct context *context)
{

	assert(context != NULL);

	int err;

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			size_t block_count = component->b_x * component->b_y;
			for (size_t j = 0; j < block_count; j++) {
				cdf_block_reorder(&component->flt_buffer[j], INVERSE_CDF_INDEX_MAP);
			}
		}
	}

	err = conv_blocks_to_frame(context);
	RETURN_IF(err);

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			printf("Inverse transform on component %i...\n", i);

			size_t width = component->b_x * 8;
			size_t height = component->b_y * 8;

			for (size_t c = 0; c < width; c++) {
				float *buffer = component->frame_buffer + c;
				undo_lifting(buffer, width * 4, height / 4, CDF53_ALPHA, CDF53_BETA, CDF53_SCALE);
				undo_lifting(buffer, width * 2, height / 2, CDF53_ALPHA, CDF53_BETA, CDF53_SCALE);
				undo_lifting(buffer, width * 1, height / 1, CDF53_ALPHA, CDF53_BETA, CDF53_SCALE);
			}

			for (size_t r = 0; r < height; r++) {
				float *buffer = component->frame_buffer + (r*width);
				undo_lifting(buffer, 4, width / 4, CDF53_ALPHA, CDF53_BETA, CDF53_SCALE);
				undo_lifting(buffer, 2, width / 2, CDF53_ALPHA, CDF53_BETA, CDF53_SCALE);
				undo_lifting(buffer, 1, width / 1, CDF53_ALPHA, CDF53_BETA, CDF53_SCALE);
			}

			// level shift
			size_t img_size = width * height;
			for (size_t j = 0; j < img_size; j++) {
				component->frame_buffer[j] += shift;
			}
		}
	}

	return RET_SUCCESS;
}

int forward_cdf53(struct context *context)
{
	assert(context != NULL);

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			printf("Forward transform on component %i...\n", i);

			size_t width = component->b_x * 8;
			size_t height = component->b_y * 8;

			// level shift
			size_t img_size = width * height;
			for (size_t j = 0; j < img_size; j++) {
				component->frame_buffer[j] -= shift;
			}

			for (size_t r = 0; r < height; r++) {
				float *buffer = component->frame_buffer + (r*width);
				lifting(buffer, 1, width / 1, CDF53_ALPHA, CDF53_BETA, CDF53_SCALE);
				lifting(buffer, 2, width / 2, CDF53_ALPHA, CDF53_BETA, CDF53_SCALE);
				lifting(buffer, 4, width / 4, CDF53_ALPHA, CDF53_BETA, CDF53_SCALE);
			}

			for (size_t c = 0; c < width; c++) {
				float *buffer = component->frame_buffer + c;
				lifting(buffer, width * 1, height / 1, CDF53_ALPHA, CDF53_BETA, CDF53_SCALE);
				lifting(buffer, width * 2, height / 2, CDF53_ALPHA, CDF53_BETA, CDF53_SCALE);
				lifting(buffer, width * 4, height / 4, CDF53_ALPHA, CDF53_BETA, CDF53_SCALE);
			}
		}
	}

	int err = conv_frame_to_blocks(context);
	RETURN_IF(err);

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			size_t block_count = component->b_x * component->b_y;
			for (size_t j = 0; j < block_count; j++) {
				cdf_block_reorder(&component->flt_buffer[j], FORWARD_CDF_INDEX_MAP);
			}
		}
	}

	return RET_SUCCESS;
}

int inverse_cdf97(struct context *context)
{
	assert(context != NULL);

	int err;

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			size_t block_count = component->b_x * component->b_y;
			for (size_t j = 0; j < block_count; j++) {
				cdf_block_reorder(&component->flt_buffer[j], INVERSE_CDF_INDEX_MAP);
			}
		}
	}

	err = conv_blocks_to_frame(context);
	RETURN_IF(err);

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			printf("Inverse transform on component %i...\n", i);

			size_t width = component->b_x * 8;
			size_t height = component->b_y * 8;

			for (size_t c = 0; c < width; c++) {
				float *buffer = component->frame_buffer + c;
				undo_lifting(buffer, width * 4, height / 4, CDF97_GAMMA, CDF97_DELTA, CDF97_SCALE);
				undo_lifting(buffer, width * 4, height / 4, CDF97_ALPHA, CDF97_BETA, 1.0f);
				undo_lifting(buffer, width * 2, height / 2, CDF97_GAMMA, CDF97_DELTA, CDF97_SCALE);
				undo_lifting(buffer, width * 2, height / 2, CDF97_ALPHA, CDF97_BETA, 1.0f);
				undo_lifting(buffer, width * 1, height / 1, CDF97_GAMMA, CDF97_DELTA, CDF97_SCALE);
				undo_lifting(buffer, width * 1, height / 1, CDF97_ALPHA, CDF97_BETA, 1.0f);
			}

			for (size_t r = 0; r < height; r++) {
				float *buffer = component->frame_buffer + (r*width);
				undo_lifting(buffer, 4, width / 4, CDF97_GAMMA, CDF97_DELTA, CDF97_SCALE);
				undo_lifting(buffer, 4, width / 4, CDF97_ALPHA, CDF97_BETA, 1.0f);
				undo_lifting(buffer, 2, width / 2, CDF97_GAMMA, CDF97_DELTA, CDF97_SCALE);
				undo_lifting(buffer, 2, width / 2, CDF97_ALPHA, CDF97_BETA, 1.0f);
				undo_lifting(buffer, 1, width / 1, CDF97_GAMMA, CDF97_DELTA, CDF97_SCALE);
				undo_lifting(buffer, 1, width / 1, CDF97_ALPHA, CDF97_BETA, 1.0f);
			}

			// level shift
			size_t img_size = width * height;
			for (size_t j = 0; j < img_size; j++) {
				component->frame_buffer[j] += shift;
			}
		}
	}

	return RET_SUCCESS;
}

int forward_cdf97(struct context *context)
{
	assert(context != NULL);

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			printf("Forward transform on component %i...\n", i);

			size_t width = component->b_x * 8;
			size_t height = component->b_y * 8;

			// level shift
			size_t img_size = width * height;
			for (size_t j = 0; j < img_size; j++) {
				component->frame_buffer[j] -= shift;
			}

			for (size_t r = 0; r < height; r++) {
				float *buffer = component->frame_buffer + (r*width);
				lifting(buffer, 1, width / 1, CDF97_ALPHA, CDF97_BETA, 1.0f);
				lifting(buffer, 1, width / 1, CDF97_GAMMA, CDF97_DELTA, CDF97_SCALE);
				lifting(buffer, 2, width / 2, CDF97_ALPHA, CDF97_BETA, 1.0f);
				lifting(buffer, 2, width / 2, CDF97_GAMMA, CDF97_DELTA, CDF97_SCALE);
				lifting(buffer, 4, width / 4, CDF97_ALPHA, CDF97_BETA, 1.0f);
				lifting(buffer, 4, width / 4, CDF97_GAMMA, CDF97_DELTA, CDF97_SCALE);
			}

			for (size_t c = 0; c < width; c++) {
				float *buffer = component->frame_buffer + c;
				lifting(buffer, width * 1, height / 1, CDF97_ALPHA, CDF97_BETA, 1.0f);
				lifting(buffer, width * 1, height / 1, CDF97_GAMMA, CDF97_DELTA, CDF97_SCALE);
				lifting(buffer, width * 2, height / 2, CDF97_ALPHA, CDF97_BETA, 1.0f);
				lifting(buffer, width * 2, height / 2, CDF97_GAMMA, CDF97_DELTA, CDF97_SCALE);
				lifting(buffer, width * 4, height / 4, CDF97_ALPHA, CDF97_BETA, 1.0f);
				lifting(buffer, width * 4, height / 4, CDF97_GAMMA, CDF97_DELTA, CDF97_SCALE);
			}
		}
	}

	int err = conv_frame_to_blocks(context);
	RETURN_IF(err);

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			size_t block_count = component->b_x * component->b_y;
			for (size_t j = 0; j < block_count; j++) {
				cdf_block_reorder(&component->flt_buffer[j], FORWARD_CDF_INDEX_MAP);
			}
		}
	}

	return RET_SUCCESS;
}

static void lifting_rb_predict_hv(float *buffer, int step, size_t width, size_t height, float p)
{
	assert(width  % 2 == 0);
	assert(height % 2 == 0);

	size_t rowsize = width * step;

	float *curr_row = buffer;
	float *prev_row, *next_row;
	prev_row = next_row = curr_row + rowsize * step;
	for (size_t y = 0; y < height; y++) {
		for (size_t x = (y + 1) % 2; x < width; x += 2) {
			size_t prev_x = (x > 0) ? x-1 : x+1;
			size_t next_x = (x+1 < width) ? x+1 : x-1;

			float left = curr_row[prev_x * step];
			float right = curr_row[next_x * step];
			float up = prev_row[x * step];
			float down = next_row[x * step];
			curr_row[x * step] += p * (left + right + up + down);
		}
		prev_row = curr_row;
		curr_row = next_row;
		next_row = (y + 1 < height) ? next_row + rowsize * step : prev_row;
	}
}

static void lifting_rb_predict_diag(float *buffer, int step, size_t width, size_t height, float p)
{
	assert(width  % 2 == 0);
	assert(height % 2 == 0);

	size_t rowsize = width * step;

	float *prev_row = buffer;
	float *curr_row = prev_row + rowsize * step;
	float *next_row = curr_row + rowsize * step;
	for (size_t y = 1; y < height; y += 2) {
		for (size_t x = 1; x < width; x += 2) {
			size_t prev_x = x-1;
			size_t next_x = (x+1 < width) ? x+1 : x-1;

			float tl = prev_row[prev_x * step];
			float tr = prev_row[next_x * step];
			float bl = next_row[prev_x * step];
			float br = next_row[next_x * step];
			curr_row[x * step] += p * (tl + tr + bl + br);
		}
		prev_row = next_row;
		curr_row = prev_row + rowsize * step;
		next_row = (y + 1 < height) ? curr_row + rowsize * step : prev_row;
	}
}

static void lifting_rb_update_hv(float *buffer, int step, size_t width, size_t height, float p)
{
	assert(width  % 2 == 0);
	assert(height % 2 == 0);

	size_t rowsize = width * step;

	float *curr_row = buffer;
	float *prev_row, *next_row;
	prev_row = next_row = curr_row + rowsize * step;
	for (size_t y = 0; y < height; y++) {
		for (size_t x = y % 2; x < width; x += 2) {
			size_t prev_x = (x > 0) ? x-1 : x+1;
			size_t next_x = (x+1 < width) ? x+1 : x-1;

			float left = curr_row[prev_x * step];
			float right = curr_row[next_x * step];
			float up = prev_row[x * step];
			float down = next_row[x * step];
			curr_row[x * step] += p * (left + right + up + down);
		}
		prev_row = curr_row;
		curr_row = next_row;
		next_row = (y + 1 < height) ? next_row + rowsize * step : prev_row;
	}
}

static void lifting_rb_update_diag(float *buffer, int step, size_t width, size_t height, float p)
{
	assert(width  % 2 == 0);
	assert(height % 2 == 0);

	size_t rowsize = width * step;

	float *curr_row = buffer;
	float *next_row = curr_row + rowsize * step;
	float *prev_row = next_row;
	for (size_t y = 0; y < height; y += 2) {
		for (size_t x = 0; x < width; x += 2) {
			size_t prev_x = (x > 0) ? x-1 : x+1;
			// no need to check if we are at the rightmost column: for every
			// "blue square" there is always a "yellow square" at the bottom
			// right; this is verified by the assertions above
			size_t next_x = x+1;

			float tl = prev_row[prev_x * step];
			float tr = prev_row[next_x * step];
			float bl = next_row[prev_x * step];
			float br = next_row[next_x * step];
			curr_row[x * step] += p * (tl + tr + bl + br);
		}
		prev_row = next_row;
		curr_row = prev_row + rowsize * step;
		// again, no need to check if we are at the bottommost row: same idea as
		// for the `next_x` variable above
		next_row = curr_row + rowsize * step;
	}
}

static void lifting_rb_scale_hv(float *buffer, int step, size_t width, size_t height, float p)
{
	assert(width  % 2 == 0);
	assert(height % 2 == 0);

	size_t rowsize = width * step;

	for (size_t y = 0; y < height; y++) {
		for (size_t x = 0; x < width; x++) {
			if (x % 2 == y % 2) {
				buffer[y * step * rowsize + x * step] *= p;
			}
			else {
				buffer[y * step * rowsize + x * step] /= -p;
			}
		}
	}
}

static void lifting_rb_scale_diag(float *buffer, int step, size_t width, size_t height, float p)
{
	assert(width  % 2 == 0);
	assert(height % 2 == 0);

	size_t rowsize = width * step;

	for (size_t y = 0; y < height; y += 2) {
		for (size_t x = 0; x < width; x += 2) {
			buffer[y * step * rowsize + x * step] *= p;
		}
	}
	for (size_t y = 1; y < height; y += 2) {
		for (size_t x = 1; x < width; x += 2) {
			buffer[y * step * rowsize + x * step] /= -p;
		}
	}
}

static void lifting_rb_cdf53(float *buffer, int step, size_t width, size_t height, float p1, float p2, float scale)
{
	lifting_rb_predict_hv(buffer, step, width, height, p1);
	lifting_rb_update_hv(buffer, step, width, height, p2);
	lifting_rb_scale_hv(buffer, step, width, height, scale);
	lifting_rb_predict_diag(buffer, step, width, height, p1);
	lifting_rb_update_diag(buffer, step, width, height, p2);
	lifting_rb_scale_diag(buffer, step, width, height, scale);
}

static void lifting_rb_cdf97(float *buffer, int step, size_t width, size_t height, float p1, float p2, float p3, float p4, float scale)
{
	lifting_rb_predict_hv(buffer, step, width, height, p1);
	lifting_rb_update_hv(buffer, step, width, height, p2);
	lifting_rb_predict_hv(buffer, step, width, height, p3);
	lifting_rb_update_hv(buffer, step, width, height, p4);
	lifting_rb_scale_hv(buffer, step, width, height, scale);
	lifting_rb_predict_diag(buffer, step, width, height, p1);
	lifting_rb_update_diag(buffer, step, width, height, p2);
	lifting_rb_predict_diag(buffer, step, width, height, p3);
	lifting_rb_update_diag(buffer, step, width, height, p4);
	lifting_rb_scale_diag(buffer, step, width, height, scale);
}

static void undo_lifting_rb_predict_hv(float *buffer, int step, size_t width, size_t height, float p)
{
	assert(width  % 2 == 0);
	assert(height % 2 == 0);

	size_t rowsize = width * step;

	float *curr_row = buffer;
	float *prev_row, *next_row;
	prev_row = next_row = curr_row + rowsize * step;
	for (size_t y = 0; y < height; y++) {
		for (size_t x = (y + 1) % 2; x < width; x += 2) {
			size_t prev_x = (x > 0) ? x-1 : x+1;
			size_t next_x = (x+1 < width) ? x+1 : x-1;

			float left = curr_row[prev_x * step];
			float right = curr_row[next_x * step];
			float up = prev_row[x * step];
			float down = next_row[x * step];
			curr_row[x * step] -= p * (left + right + up + down);
		}
		prev_row = curr_row;
		curr_row = next_row;
		next_row = (y + 1 < height) ? next_row + rowsize * step : prev_row;
	}
}

static void undo_lifting_rb_predict_diag(float *buffer, int step, size_t width, size_t height, float p)
{
	assert(width  % 2 == 0);
	assert(height % 2 == 0);

	size_t rowsize = width * step;

	float *prev_row = buffer;
	float *curr_row = prev_row + rowsize * step;
	float *next_row = curr_row + rowsize * step;
	for (size_t y = 1; y < height; y += 2) {
		for (size_t x = 1; x < width; x += 2) {
			size_t prev_x = x-1;
			size_t next_x = (x+1 < width) ? x+1 : x-1;

			float tl = prev_row[prev_x * step];
			float tr = prev_row[next_x * step];
			float bl = next_row[prev_x * step];
			float br = next_row[next_x * step];
			curr_row[x * step] -= p * (tl + tr + bl + br);
		}
		prev_row = next_row;
		curr_row = prev_row + rowsize * step;
		next_row = (y + 1 < height) ? curr_row + rowsize * step : prev_row;
	}
}

static void undo_lifting_rb_update_hv(float *buffer, int step, size_t width, size_t height, float p)
{
	assert(width  % 2 == 0);
	assert(height % 2 == 0);

	size_t rowsize = width * step;

	float *curr_row = buffer;
	float *prev_row, *next_row;
	prev_row = next_row = curr_row + rowsize * step;
	for (size_t y = 0; y < height; y++) {
		for (size_t x = y % 2; x < width; x += 2) {
			size_t prev_x = (x > 0) ? x-1 : x+1;
			size_t next_x = (x+1 < width) ? x+1 : x-1;

			float left = curr_row[prev_x * step];
			float right = curr_row[next_x * step];
			float up = prev_row[x * step];
			float down = next_row[x * step];
			curr_row[x * step] -= p * (left + right + up + down);
		}
		prev_row = curr_row;
		curr_row = next_row;
		next_row = (y + 1 < height) ? next_row + rowsize * step : prev_row;
	}
}

static void undo_lifting_rb_update_diag(float *buffer, int step, size_t width, size_t height, float p)
{
	assert(width  % 2 == 0);
	assert(height % 2 == 0);

	size_t rowsize = width * step;

	float *curr_row = buffer;
	float *next_row = curr_row + rowsize * step;
	float *prev_row = next_row;
	for (size_t y = 0; y < height; y += 2) {
		for (size_t x = 0; x < width; x += 2) {
			size_t prev_x = (x > 0) ? x-1 : x+1;
			// no need to check if we are at the rightmost column: for every
			// "blue square" there is always a "yellow square" at the bottom
			// right; this is verified by the assertions above
			size_t next_x = x+1;

			float tl = prev_row[prev_x * step];
			float tr = prev_row[next_x * step];
			float bl = next_row[prev_x * step];
			float br = next_row[next_x * step];
			curr_row[x * step] -= p * (tl + tr + bl + br);
		}
		prev_row = next_row;
		curr_row = prev_row + rowsize * step;
		// again, no need to check if we are at the bottommost row: same idea as
		// for the `next_x` variable above
		next_row = curr_row + rowsize * step;
	}
}

static void undo_lifting_rb_scale_hv(float *buffer, int step, size_t width, size_t height, float p)
{
	assert(width  % 2 == 0);
	assert(height % 2 == 0);

	size_t rowsize = width * step;

	for (size_t y = 0; y < height; y++) {
		for (size_t x = 0; x < width; x++) {
			if (x % 2 == y % 2) {
				buffer[y * step * rowsize + x * step] /= p;
			}
			else {
				buffer[y * step * rowsize + x * step] *= -p;
			}
		}
	}
}

static void undo_lifting_rb_scale_diag(float *buffer, int step, size_t width, size_t height, float p)
{
	assert(width  % 2 == 0);
	assert(height % 2 == 0);

	size_t rowsize = width * step;

	for (size_t y = 0; y < height; y += 2) {
		for (size_t x = 0; x < width; x += 2) {
			buffer[y * step * rowsize + x * step] /= p;
		}
	}
	for (size_t y = 1; y < height; y += 2) {
		for (size_t x = 1; x < width; x += 2) {
			buffer[y * step * rowsize + x * step] *= -p;
		}
	}
}

static void undo_lifting_rb_cdf53(float *buffer, int step, size_t width, size_t height, float p1, float p2, float scale)
{
	undo_lifting_rb_scale_diag(buffer, step, width, height, scale);
	undo_lifting_rb_update_diag(buffer, step, width, height, p2);
	undo_lifting_rb_predict_diag(buffer, step, width, height, p1);
	undo_lifting_rb_scale_hv(buffer, step, width, height, scale);
	undo_lifting_rb_update_hv(buffer, step, width, height, p2);
	undo_lifting_rb_predict_hv(buffer, step, width, height, p1);
}

static void undo_lifting_rb_cdf97(float *buffer, int step, size_t width, size_t height, float p1, float p2, float p3, float p4, float scale)
{
	undo_lifting_rb_scale_diag(buffer, step, width, height, scale);
	undo_lifting_rb_update_diag(buffer, step, width, height, p4);
	undo_lifting_rb_predict_diag(buffer, step, width, height, p3);
	undo_lifting_rb_update_diag(buffer, step, width, height, p2);
	undo_lifting_rb_predict_diag(buffer, step, width, height, p1);
	undo_lifting_rb_scale_hv(buffer, step, width, height, scale);
	undo_lifting_rb_update_hv(buffer, step, width, height, p4);
	undo_lifting_rb_predict_hv(buffer, step, width, height, p3);
	undo_lifting_rb_update_hv(buffer, step, width, height, p2);
	undo_lifting_rb_predict_hv(buffer, step, width, height, p1);
}

static const float CDF53RB_ALPHA = -0.25f;
static const float CDF53RB_BETA  = 0.125f;
static const float CDF53RB_SCALE = M_SQRT2;
static const float CDF97RB_ALPHA = -1.5861343f / 2.f;
static const float CDF97RB_BETA  = -0.052980119f / 2.f;
static const float CDF97RB_GAMMA = 0.88291108f / 2.f;
static const float CDF97RB_DELTA = 0.44350685f / 2.f;
static const float CDF97RB_SCALE = 1.1496044f;

int inverse_cdf53rb(struct context *context)
{
	assert(context != NULL);

	int err;

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			size_t block_count = component->b_x * component->b_y;
			for (size_t j = 0; j < block_count; j++) {
				cdf_block_reorder(&component->flt_buffer[j], INVERSE_CDF_INDEX_MAP);
			}
		}
	}

	err = conv_blocks_to_frame(context);
	RETURN_IF(err);

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			printf("Inverse transform on component %i...\n", i);

			size_t width = component->b_x * 8;
			size_t height = component->b_y * 8;

			undo_lifting_rb_cdf53(component->frame_buffer, 4, width / 4, height / 4, CDF53RB_ALPHA, CDF53RB_BETA, CDF53RB_SCALE);
			undo_lifting_rb_cdf53(component->frame_buffer, 2, width / 2, height / 2, CDF53RB_ALPHA, CDF53RB_BETA, CDF53RB_SCALE);
			undo_lifting_rb_cdf53(component->frame_buffer, 1, width / 1, height / 1, CDF53RB_ALPHA, CDF53RB_BETA, CDF53RB_SCALE);

			// level shift
			size_t img_size = width * height;
			for (size_t j = 0; j < img_size; j++) {
				component->frame_buffer[j] += shift;
			}
		}
	}

	return RET_SUCCESS;
}

int forward_cdf53rb(struct context *context)
{
	assert(context != NULL);

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			printf("Forward transform on component %i...\n", i);

			size_t width = component->b_x * 8;
			size_t height = component->b_y * 8;

			// level shift
			size_t img_size = width * height;
			for (size_t j = 0; j < img_size; j++) {
				component->frame_buffer[j] -= shift;
			}

			lifting_rb_cdf53(component->frame_buffer, 1, width / 1, height / 1, CDF53RB_ALPHA, CDF53RB_BETA, CDF53RB_SCALE);
			lifting_rb_cdf53(component->frame_buffer, 2, width / 2, height / 2, CDF53RB_ALPHA, CDF53RB_BETA, CDF53RB_SCALE);
			lifting_rb_cdf53(component->frame_buffer, 4, width / 4, height / 4, CDF53RB_ALPHA, CDF53RB_BETA, CDF53RB_SCALE);
		}
	}

	int err = conv_frame_to_blocks(context);
	RETURN_IF(err);

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			size_t block_count = component->b_x * component->b_y;
			for (size_t j = 0; j < block_count; j++) {
				cdf_block_reorder(&component->flt_buffer[j], FORWARD_CDF_INDEX_MAP);
			}
		}
	}

	return RET_SUCCESS;
}

int inverse_cdf97rb(struct context *context)
{
	assert(context != NULL);

	int err;

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			size_t block_count = component->b_x * component->b_y;
			for (size_t j = 0; j < block_count; j++) {
				cdf_block_reorder(&component->flt_buffer[j], INVERSE_CDF_INDEX_MAP);
			}
		}
	}

	err = conv_blocks_to_frame(context);
	RETURN_IF(err);

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			printf("Inverse transform on component %i...\n", i);

			size_t width = component->b_x * 8;
			size_t height = component->b_y * 8;

			undo_lifting_rb_cdf97(component->frame_buffer, 4, width / 4, height / 4, CDF97RB_ALPHA, CDF97RB_BETA, CDF97RB_GAMMA, CDF97RB_DELTA, CDF97RB_SCALE);
			undo_lifting_rb_cdf97(component->frame_buffer, 2, width / 2, height / 2, CDF97RB_ALPHA, CDF97RB_BETA, CDF97RB_GAMMA, CDF97RB_DELTA, CDF97RB_SCALE);
			undo_lifting_rb_cdf97(component->frame_buffer, 1, width / 1, height / 1, CDF97RB_ALPHA, CDF97RB_BETA, CDF97RB_GAMMA, CDF97RB_DELTA, CDF97RB_SCALE);

			// level shift
			size_t img_size = width * height;
			for (size_t j = 0; j < img_size; j++) {
				component->frame_buffer[j] += shift;
			}
		}
	}

	return RET_SUCCESS;
}

int forward_cdf97rb(struct context *context)
{
	assert(context != NULL);

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			printf("Forward transform on component %i...\n", i);

			size_t width = component->b_x * 8;
			size_t height = component->b_y * 8;

			// level shift
			size_t img_size = width * height;
			for (size_t j = 0; j < img_size; j++) {
				component->frame_buffer[j] -= shift;
			}

			lifting_rb_cdf97(component->frame_buffer, 1, width / 1, height / 1, CDF97RB_ALPHA, CDF97RB_BETA, CDF97RB_GAMMA, CDF97RB_DELTA, CDF97RB_SCALE);
			lifting_rb_cdf97(component->frame_buffer, 2, width / 2, height / 2, CDF97RB_ALPHA, CDF97RB_BETA, CDF97RB_GAMMA, CDF97RB_DELTA, CDF97RB_SCALE);
			lifting_rb_cdf97(component->frame_buffer, 4, width / 4, height / 4, CDF97RB_ALPHA, CDF97RB_BETA, CDF97RB_GAMMA, CDF97RB_DELTA, CDF97RB_SCALE);
		}
	}

	int err = conv_frame_to_blocks(context);
	RETURN_IF(err);

	for (int i = 0; i < 256; ++i) {
		struct component *component = &context->component[i];
		if (component->int_buffer != NULL) {
			size_t block_count = component->b_x * component->b_y;
			for (size_t j = 0; j < block_count; j++) {
				cdf_block_reorder(&component->flt_buffer[j], FORWARD_CDF_INDEX_MAP);
			}
		}
	}

	return RET_SUCCESS;
}

static float get_smrt_matrix_coefficient(int p, int k1, int k2, float *xs)
{
	float res = 0.f;
	for (int n1 = 0; n1 < 8; n1++) {
		for (int n2 = 0; n2 < 8; n2++) {
			int z = (n1*k1 + n2*k2) % 8;
			if (z == p) {
				res += xs[n1*8+n2];
			}
			else if (z == p+4) {
				res -= xs[n1*8+n2];
			}
		}
	}
	return res;
}

static void inv_smrt_transform(struct flt_block *flt_block)
{
	float *m = flt_block->c;

	float xq0[8][8] = {
		{ m[0*8+0],  m[0*8+1],  m[0*8+5],  m[0*8+1],  m[0*8+7],  m[0*8+1],  m[0*8+5],  m[0*8+1]},
		{ m[1*8+0],  m[1*8+1],  m[4*8+3],  m[1*8+5],  m[1*8+7],  m[1*8+6],  m[4*8+4],  m[2*8+4]},
		{ m[5*8+0],  m[3*8+3],  m[5*8+5],  m[3*8+4],  m[5*8+7],  m[3*8+3],  m[5*8+6],  m[3*8+4]},
		{ m[1*8+0],  m[1*8+5],  m[4*8+4],  m[1*8+1],  m[1*8+7],  m[2*8+4],  m[4*8+3],  m[1*8+6]},
		{ m[7*8+0],  m[7*8+1],  m[7*8+5],  m[7*8+1],  m[7*8+7],  m[7*8+1],  m[7*8+5],  m[7*8+1]},
		{ m[1*8+0],  m[1*8+6],  m[4*8+3],  m[2*8+4],  m[1*8+7],  m[1*8+1],  m[4*8+4],  m[1*8+5]},
		{ m[5*8+0],  m[3*8+4],  m[5*8+6],  m[3*8+3],  m[5*8+7],  m[3*8+4],  m[5*8+5],  m[3*8+3]},
		{ m[1*8+0],  m[2*8+4],  m[4*8+4],  m[1*8+6],  m[1*8+7],  m[1*8+5],  m[4*8+3],  m[1*8+1]}
	};

	float xq1[8][8] = {
		{ 0.f,       m[0*8+2],  0.f,       m[0*8+4],  0.f,      -m[0*8+2],  0.f,      -m[0*8+4]},
		{ m[2*8+0],  m[2*8+1],  m[2*8+5],  m[3*8+4],  m[2*8+7], -m[2*8+4],  m[4*8+6], -m[1*8+4]},
		{ 0.f,       m[5*8+2],  0.f,       m[6*8+4],  0.f,      -m[5*8+2],  0.f,      -m[6*8+4]},
		{ m[4*8+0],  m[2*8+4],  m[2*8+6],  m[4*8+1],  m[4*8+7], -m[1*8+5],  m[4*8+5], -m[4*8+2]},
		{ 0.f,       m[7*8+2],  0.f,       m[7*8+4],  0.f,      -m[7*8+2],  0.f,      -m[7*8+4]},
		{-m[2*8+0],  m[2*8+4], -m[2*8+5],  m[1*8+4], -m[2*8+7], -m[2*8+1], -m[4*8+6], -m[3*8+4]},
		{ 0.f,       m[6*8+2],  0.f,       m[5*8+4],  0.f,      -m[6*8+2],  0.f,      -m[5*8+4]},
		{-m[4*8+0],  m[1*8+5], -m[2*8+6],  m[4*8+2], -m[4*8+7], -m[2*8+4], -m[4*8+5], -m[4*8+1]}
	};

	float xq2[8][8] = {
		{ 0.f,       m[0*8+3],  m[0*8+6], -m[0*8+3],  0.f,       m[0*8+3], -m[0*8+6], -m[0*8+3]},
		{ m[3*8+0],  m[3*8+1],  m[3*8+5], -m[3*8+3],  m[3*8+7],  m[3*8+2], -m[3*8+6], -m[1*8+6]},
		{ m[6*8+0],  m[5*8+3],  m[6*8+5], -m[6*8+3],  m[6*8+7],  m[5*8+3], -m[6*8+6], -m[6*8+3]},
		{-m[3*8+0],  m[3*8+3],  m[3*8+6], -m[3*8+1], -m[3*8+7],  m[1*8+6], -m[3*8+5], -m[3*8+2]},
		{ 0.f,       m[7*8+3],  m[7*8+6], -m[7*8+3],  0.f,       m[7*8+3], -m[7*8+6], -m[7*8+3]},
		{ m[3*8+0],  m[3*8+2],  m[3*8+5], -m[1*8+6],  m[3*8+7],  m[3*8+1], -m[3*8+6], -m[3*8+3]},
		{-m[6*8+0],  m[6*8+3],  m[6*8+6], -m[5*8+3], -m[6*8+7],  m[6*8+3], -m[6*8+5], -m[5*8+3]},
		{-m[3*8+0],  m[1*8+6],  m[3*8+6], -m[3*8+2], -m[3*8+7],  m[3*8+3], -m[3*8+5], -m[3*8+1]}
	};

	float xq3[8][8] = {
		{ 0.f,       m[0*8+4],  0.f,       m[0*8+2],  0.f,      -m[0*8+4],  0.f,      -m[0*8+2]},
		{ m[4*8+0],  m[4*8+1],  m[4*8+5],  m[2*8+4],  m[4*8+7], -m[4*8+2],  m[2*8+6], -m[1*8+5]},
		{ 0.f,       m[5*8+4],  0.f,       m[6*8+2],  0.f,      -m[5*8+4],  0.f,      -m[6*8+2]},
		{ m[2*8+0],  m[3*8+4],  m[4*8+6],  m[2*8+1],  m[2*8+7], -m[1*8+4],  m[2*8+5], -m[2*8+4]},
		{ 0.f,       m[7*8+4],  0.f,       m[7*8+2],  0.f,      -m[7*8+4],  0.f,      -m[7*8+2]},
		{-m[4*8+0],  m[4*8+2], -m[4*8+5],  m[1*8+5], -m[4*8+7], -m[4*8+1], -m[2*8+6], -m[2*8+4]},
		{ 0.f,       m[6*8+4],  0.f,       m[5*8+2],  0.f,      -m[6*8+4],  0.f,      -m[5*8+2]},
		{-m[2*8+0],  m[1*8+4], -m[4*8+6],  m[2*8+4], -m[2*8+7], -m[3*8+4], -m[2*8+5], -m[2*8+1]}
	};

	for (int n1 = 0; n1 < 8; n1++) {
		for (int n2 = 0; n2 < 8; n2++) {
			float sum = 0.f;
			for (int k1 = 0; k1 < 8; k1++) {
				for (int k2 = 0; k2 < 8; k2++) {
					int z = (n1*k1+n2*k2) % 8;
					switch (z) {
						case 0:
							sum += xq0[k1][k2];
							break;
						case 1:
							sum += xq1[k1][k2];
							break;
						case 2:
							sum += xq2[k1][k2];
							break;
						case 3:
							sum += xq3[k1][k2];
							break;
						case 4:
							sum -= xq0[k1][k2];
							break;
						case 5:
							sum -= xq1[k1][k2];
							break;
						case 6:
							sum -= xq2[k1][k2];
							break;
						case 7:
							sum -= xq3[k1][k2];
							break;
					}
				}
			}

			sum /= 64.f;
			flt_block->c[n1*8+n2] = sum;
		}
	}

}

static void fwd_smrt_transform(struct flt_block *flt_block)
{
	static const int matrix_map[64] = {
		0, 0, 1, 2, 3, 0, 2, 0,
		0, 0, 1, 2, 3, 0, 0, 0,
		1, 1, 0, 1, 1, 1, 1, 1,
		2, 2, 2, 0, 0, 2, 2, 2,
		3, 3, 3, 0, 0, 3, 3, 3,
		0, 2, 1, 2, 3, 0, 0, 0,
		2, 3, 1, 2, 3, 2, 2, 2,
		0, 0, 1, 2, 3, 0, 2, 0
	};

	static const int k1_map[64] = {
		0, 0, 0, 0, 0, 0, 0, 0,
		1, 1, 7, 7, 7, 3, 5, 1,
		1, 1, 7, 3, 5, 1, 3, 1,
		1, 1, 5, 2, 6, 1, 3, 1,
		1, 1, 5, 1, 3, 1, 3, 1,
		2, 3, 2, 2, 2, 2, 6, 2,
		2, 3, 6, 6, 6, 2, 6, 2,
		4, 4, 4, 4, 4, 4, 4, 4,
	};

	static const int k2_map[64] = {
		0, 1, 1, 1, 1, 2, 2, 4,
		0, 1, 1, 1, 1, 1, 1, 4,
		0, 1, 1, 1, 1, 2, 2, 4,
		0, 1, 1, 1, 1, 2, 2, 4,
		0, 1, 1, 2, 2, 2, 2, 4,
		0, 1, 1, 1, 1, 2, 2, 4,
		0, 1, 1, 1, 1, 2, 2, 4,
		0, 1, 1, 1, 1, 2, 2, 4,
	};

	float tmp[64];
	for (int k1 = 0; k1 < 8; k1++) {
		for (int k2 = 0; k2 < 8; k2++) {
			int index = k1*8+k2;
			int p_m = matrix_map[index];
			int k1_m = k1_map[index];
			int k2_m = k2_map[index];
			tmp[index] = get_smrt_matrix_coefficient(p_m, k1_m, k2_m, flt_block->c);
		}
	}

	for (int i = 0; i < 64; i++) {
		flt_block->c[i] = tmp[i];
	}
}

int inverse_smrt(struct context *context)
{
	assert(context != NULL);

	int err;

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		if (context->component[i].int_buffer != NULL) {
			printf("Inverse transform on component %i...\n", i);

			size_t blocks = context->component[i].b_x * context->component[i].b_y;

			for (size_t b = 0; b < blocks; ++b) {
				struct flt_block *flt_block = &context->component[i].flt_buffer[b];

				inv_smrt_transform(flt_block);

				// level shift
				for (int j = 0; j < 64; ++j) {
					flt_block->c[j] += shift;
				}
			}
		}
	}

	err = conv_blocks_to_frame(context);
	RETURN_IF(err);

	return RET_SUCCESS;
}

int forward_smrt(struct context *context)
{
	assert(context != NULL);

	int err = conv_frame_to_blocks(context);
	RETURN_IF(err);

	/* precision */
	uint8_t P = context->P;
	int shift = 1 << (P - 1);

	for (int i = 0; i < 256; ++i) {
		if (context->component[i].int_buffer != NULL) {
			printf("Forward transform on component %i...\n", i);

			size_t blocks = context->component[i].b_x * context->component[i].b_y;

			for (size_t b = 0; b < blocks; ++b) {
				struct flt_block *flt_block = &context->component[i].flt_buffer[b];

				// level shift
				for (int j = 0; j < 64; ++j) {
					flt_block->c[j] -= shift;
				}

				fwd_smrt_transform(flt_block);
			}
		}
	}

	return RET_SUCCESS;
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
