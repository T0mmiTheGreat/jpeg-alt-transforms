#ifndef JPEG_IMGPROC_H
#define JPEG_IMGPROC_H

#include "common.h"
#include "coeffs.h"

/* for each component: remove quantization */
int dequantize(struct context *context);

int quantize(struct context *context);

void dequantize_block(struct int_block *int_block, struct flt_block *flt_block, struct qtable *qtable);

int inverse_dct(struct context *context);

int forward_dct(struct context *context);

int inverse_ldct(struct context *context);

int forward_ldct(struct context *context);

int inverse_dcht(struct context *context);

int forward_dcht(struct context *context);

int inverse_wht(struct context *context);

int forward_wht(struct context *context);

int inverse_dht(struct context *context);

int forward_dht(struct context *context);

int inverse_cdf53(struct context *context);

int forward_cdf53(struct context *context);

int inverse_cdf97(struct context *context);

int forward_cdf97(struct context *context);

int inverse_cdf53rb(struct context *context);

int forward_cdf53rb(struct context *context);

int inverse_cdf97rb(struct context *context);

int forward_cdf97rb(struct context *context);

int inverse_smrt(struct context *context);

int forward_smrt(struct context *context);

int conv_blocks_to_frame(struct context *context);

int conv_frame_to_blocks(struct context *context);

#endif
