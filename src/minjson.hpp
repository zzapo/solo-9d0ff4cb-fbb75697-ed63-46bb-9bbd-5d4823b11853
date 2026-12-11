// =============================================================================
// minjson.hpp — 极小的 JSON 解析器（仅用于本服务的固定请求/响应场景）。
// 支持 object / array / string / number / true / false / null，
// 字符串转义与 \uXXXX（BMP，转为 UTF-8）。无第三方依赖。
// =============================================================================

#ifndef ACOUSTIC_MINJSON_HPP
#define ACOUSTIC_MINJSON_HPP

#include <cstdint>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace minjson {

class Value {
public:
    enum Type { Null, Bool, Number, String, Array, Object };
    Type type = Null;

    bool b = false;
    double num = 0.0;
    std::string str;
    std::vector<Value> arr;
    std::map<std::string, Value> obj;

    bool is(Type t) const { return type == t; }

    const Value* find(const std::string& key) const {
        if (type != Object) return nullptr;
        auto it = obj.find(key);
        return it == obj.end() ? nullptr : &it->second;
    }

    double asNumber(double fallback = 0.0) const {
        return type == Number ? num : fallback;
    }
    bool asBool(bool fallback = false) const {
        return type == Bool ? b : fallback;
    }
    const std::string& asString() const { return str; }

    // 取第一个存在且为数值的键（兼容多种字段命名）。
    const Value* findNumber(const std::vector<std::string>& keys) const {
        for (const auto& k : keys) {
            const Value* v = find(k);
            if (v && v->type == Number) return v;
        }
        return nullptr;
    }
    const Value* findAny(const std::vector<std::string>& keys) const {
        for (const auto& k : keys) {
            const Value* v = find(k);
            if (v) return v;
        }
        return nullptr;
    }
};

class Parser {
public:
    explicit Parser(const std::string& text) : s_(text) {}

    Value parse() {
        skipWs();
        Value v = parseValue();
        skipWs();
        if (pos_ != s_.size())
            throw std::runtime_error("JSON: 根值之后存在多余字符");
        return v;
    }

private:
    const std::string& s_;
    size_t pos_ = 0;

    [[noreturn]] void fail(const std::string& msg) {
        throw std::invalid_argument("JSON 解析失败（位置 " +
                                 std::to_string(pos_) + "）：" + msg);
    }

    char peek() const { return pos_ < s_.size() ? s_[pos_] : '\0'; }
    char get() {
        if (pos_ >= s_.size()) fail("意外结束");
        return s_[pos_++];
    }
    void expect(char ch) {
        if (peek() != ch) fail(std::string("期望 '") + ch + "'");
        ++pos_;
    }
    void skipWs() {
        while (pos_ < s_.size()) {
            char c = s_[pos_];
            if (c == ' ' || c == '\t' || c == '\n' || c == '\r') ++pos_;
            else break;
        }
    }

    Value parseValue() {
        skipWs();
        char c = peek();
        if (c == '{') return parseObject();
        if (c == '[') return parseArray();
        if (c == '"') { Value v; v.type = Value::String; v.str = parseString(); return v; }
        if (c == 't' || c == 'f') return parseBool();
        if (c == 'n') return parseNull();
        if (c == '-' || c == '.' || (c >= '0' && c <= '9')) return parseNumber();
        fail("无法识别的值");
    }

    Value parseObject() {
        Value v;
        v.type = Value::Object;
        expect('{');
        skipWs();
        if (peek() == '}') { ++pos_; return v; }
        for (;;) {
            skipWs();
            if (peek() != '"') fail("对象键必须是字符串");
            std::string key = parseString();
            skipWs();
            expect(':');
            Value val = parseValue();
            v.obj.emplace(std::move(key), std::move(val));
            skipWs();
            char c = get();
            if (c == ',') continue;
            if (c == '}') break;
            fail("对象中期望 ',' 或 '}'");
        }
        return v;
    }

    Value parseArray() {
        Value v;
        v.type = Value::Array;
        expect('[');
        skipWs();
        if (peek() == ']') { ++pos_; return v; }
        for (;;) {
            v.arr.push_back(parseValue());
            skipWs();
            char c = get();
            if (c == ',') continue;
            if (c == ']') break;
            fail("数组中期望 ',' 或 ']'");
        }
        return v;
    }

    std::string parseString() {
        expect('"');
        std::string out;
        while (true) {
            char c = get();
            if (c == '"') break;
            if (c == '\\') {
                char e = get();
                switch (e) {
                    case '"': out.push_back('"'); break;
                    case '\\': out.push_back('\\'); break;
                    case '/': out.push_back('/'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case 'n': out.push_back('\n'); break;
                    case 'r': out.push_back('\r'); break;
                    case 't': out.push_back('\t'); break;
                    case 'u': {
                        unsigned cp = parseHex4();
                        if (cp >= 0xD800 && cp <= 0xDBFF) {
                            if (peek() == '\\' && pos_ + 1 < s_.size() &&
                                s_[pos_ + 1] == 'u') {
                                get(); get();
                                unsigned lo = parseHex4();
                                cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                            }
                        }
                        appendUtf8(out, cp);
                        break;
                    }
                    default: fail("非法转义");
                }
            } else {
                out.push_back(c);
            }
        }
        return out;
    }

    unsigned parseHex4() {
        unsigned v = 0;
        for (int i = 0; i < 4; ++i) {
            char c = get();
            v <<= 4;
            if (c >= '0' && c <= '9') v |= static_cast<unsigned>(c - '0');
            else if (c >= 'a' && c <= 'f') v |= static_cast<unsigned>(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') v |= static_cast<unsigned>(c - 'A' + 10);
            else fail("期望十六进制数字");
        }
        return v;
    }

    static void appendUtf8(std::string& out, unsigned cp) {
        if (cp < 0x80) out.push_back(static_cast<char>(cp));
        else if (cp < 0x800) {
            out.push_back(static_cast<char>(0xC0 | (cp >> 6)));
            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
        } else if (cp < 0x10000) {
            out.push_back(static_cast<char>(0xE0 | (cp >> 12)));
            out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
        } else {
            out.push_back(static_cast<char>(0xF0 | (cp >> 18)));
            out.push_back(static_cast<char>(0x80 | ((cp >> 12) & 0x3F)));
            out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
        }
    }

    Value parseBool() {
        if (s_.compare(pos_, 4, "true") == 0) { pos_ += 4; Value v; v.type = Value::Bool; v.b = true; return v; }
        if (s_.compare(pos_, 5, "false") == 0) { pos_ += 5; Value v; v.type = Value::Bool; v.b = false; return v; }
        fail("非法布尔值");
    }

    Value parseNull() {
        if (s_.compare(pos_, 4, "null") == 0) { pos_ += 4; return Value{}; }
        fail("非法 null");
    }

    Value parseNumber() {
        size_t start = pos_;
        if (peek() == '-') ++pos_;
        while (pos_ < s_.size()) {
            char c = s_[pos_];
            if ((c >= '0' && c <= '9') || c == '.' || c == 'e' || c == 'E' ||
                c == '+' || c == '-') ++pos_;
            else break;
        }
        Value v;
        v.type = Value::Number;
        v.num = std::stod(s_.substr(start, pos_ - start));
        return v;
    }
};

inline Value parse(const std::string& text) { return Parser(text).parse(); }

}  // namespace minjson

#endif  // ACOUSTIC_MINJSON_HPP
