"""Additional pinned genomic language-model window encoders."""

from __future__ import annotations

from .lm import CaduceusEncoder, TokenLMEncoder


class OmniDNAEncoder(TokenLMEncoder):
    """Omni-DNA (OLMo causal decoder, BPE tokens, up to 250 tokens)."""

    def _load(self) -> None:
        try:
            import olmo  # noqa: F401
        except ImportError as exc:
            raise ImportError("Omni-DNA needs ai2-olmo and datasets: pip install ai2-olmo datasets") from exc

        from transformers import AutoModelForCausalLM, AutoTokenizer

        self._tokenizer = AutoTokenizer.from_pretrained(self.model_id, revision=self.revision, trust_remote_code=True)
        self._model, info = AutoModelForCausalLM.from_pretrained(
            self.model_id, revision=self.revision, trust_remote_code=True, output_loading_info=True
        )
        if info["missing_keys"]:
            raise RuntimeError(f"{self.model_id}: checkpoint is missing weights {info['missing_keys'][:5]}")
        self._model.to(self.device).eval()
        self._dim = int(self._model.config.d_model)
        self._pad_id = int(self._tokenizer.pad_token_id)
        self.max_tokens = int(self._model.config.max_sequence_length)

    def _tokenize(self, sequences: list[str]) -> list[list[int]]:
        return self._tokenizer(sequences, truncation=False)["input_ids"]

    def _hidden(self, ids, mask):
        # OLMo's base model also computes logits; hidden_states[-1] is the
        # final normalized decoder representation, not the vocabulary scores.
        return self._model(
            input_ids=ids, attention_mask=mask, use_cache=False, output_hidden_states=True, return_dict=True
        ).hidden_states[-1]


class PlantCaduceusEncoder(CaduceusEncoder):
    """PlantCaduceus-L32 (RCPS Mamba, pre-trained on 512-base windows)."""

    max_length = 512
    max_tokens = 512


class LucaOneEncoder(TokenLMEncoder):
    """LucaOne gene representations (single-nucleotide tokens with gene type 0)."""

    def _load(self) -> None:
        from transformers import AutoModel, AutoTokenizer

        self._tokenizer = AutoTokenizer.from_pretrained(self.model_id, revision=self.revision, trust_remote_code=True)
        self._model, info = AutoModel.from_pretrained(
            self.model_id, revision=self.revision, trust_remote_code=True, output_loading_info=True,
            task_level="token_level", task_type="embedding"
        )
        if info["missing_keys"]:
            raise RuntimeError(f"{self.model_id}: checkpoint is missing weights {info['missing_keys'][:5]}")
        self._model.to(self.device).eval()
        self._dim = int(self._model.config.hidden_size)
        self._pad_id = int(self._tokenizer.pad_token_id)
        self.max_tokens = int(self._model.config.max_position_embeddings)
        self._boundary_ids = (int(self._tokenizer.cls_token_id), int(self._tokenizer.sep_token_id))

    def _tokenize(self, sequences: list[str]) -> list[list[int]]:
        # The pinned tokenizer's batch_encode_plus is broken (it expects
        # positional text in kwargs). Its scalar DNA path is correct.
        return [self._tokenizer(seq, seq_type="gene", truncation=False)["input_ids"] for seq in sequences]

    def _hidden(self, ids, mask):
        return self._model(
            input_ids=ids, attention_mask=mask, token_type_ids=self._torch.zeros_like(ids), return_dict=True
        ).last_hidden_state

    def _pool_weights(self, ids, mask):
        # Follow the authors' nucleotide mean-pooling recipe; keep N (gene
        # token 5), but exclude CLS/SEP as well as the padding mask.
        keep = mask
        for token in self._boundary_ids:
            keep = keep * (ids != token).to(mask.dtype)
        return keep


class GenaLMEncoder(TokenLMEncoder):
    """GENA-LM BERT-large T2T (bidirectional, BPE tokens, up to 512 tokens)."""

    def _load(self) -> None:
        from transformers import AutoModel, AutoTokenizer

        self._tokenizer = AutoTokenizer.from_pretrained(self.model_id, revision=self.revision, trust_remote_code=True)
        self._model, info = AutoModel.from_pretrained(
            self.model_id, revision=self.revision, trust_remote_code=True, output_loading_info=True
        )
        if info["missing_keys"]:
            raise RuntimeError(f"{self.model_id}: checkpoint is missing weights {info['missing_keys'][:5]}")
        self._model.to(self.device).eval()
        self._dim = int(self._model.config.hidden_size)
        self._pad_id = int(self._tokenizer.pad_token_id)
        self.max_tokens = int(self._model.config.max_position_embeddings)

    def _tokenize(self, sequences: list[str]) -> list[list[int]]:
        return self._tokenizer(sequences, truncation=False)["input_ids"]

    def _hidden(self, ids, mask):
        # AutoModel maps to BertForMaskedLM in this checkpoint. Match
        # DNABERT-2 pooling: CLS/SEP participate, padding does not.
        return self._model(
            input_ids=ids, attention_mask=mask, output_hidden_states=True, return_dict=True
        ).hidden_states[-1]
