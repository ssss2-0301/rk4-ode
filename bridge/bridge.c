/*
 * 網頁 <-> Cygwin64 橋接程式
 * 網頁上按「計算」時，把輸入的數字送到這裡；這裡用 Cygwin64 執行
 * Fortran 程式 (已連結 Numerical Recipes)，再把 Fortran 的輸出傳回網頁。
 *   POST /q1  -> ../q1/gaussj_main  (NR gaussj)
 *   POST /q2  -> ../q2/rk_ode       (NR rkdumb + rk4)
 * 只接受本機 127.0.0.1 連線。
 * 編譯: gcc -O2 -Wall -o bridge bridge.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <arpa/inet.h>
#include <sys/socket.h>

#define PORT 8770

static const char *CORS =
    "Access-Control-Allow-Origin: *\r\n"
    "Access-Control-Allow-Methods: GET, POST, OPTIONS\r\n"
    "Access-Control-Allow-Headers: Content-Type\r\n"
    "Access-Control-Allow-Private-Network: true\r\n";

static void reply(int fd, const char *status, const char *body)
{
    char head[512];
    int n = snprintf(head, sizeof head,
                     "HTTP/1.1 %s\r\n%sContent-Type: text/plain; charset=utf-8\r\n"
                     "Content-Length: %zu\r\nConnection: close\r\n\r\n",
                     status, CORS, strlen(body));
    write(fd, head, n);
    write(fd, body, strlen(body));
}

/* 只允許數字、正負號、小數點、e、空白、逗號與換行 */
static int safe_input(const char *s)
{
    for (; *s; s++)
        if (!strchr("0123456789+-.eE ,\t\r\n", *s)) return 0;
    return 1;
}

/* 把輸入寫進暫存檔，執行 Fortran 程式，回傳它的輸出 */
static char *run(const char *dir, const char *prog, const char *input)
{
    static char out[200000];
    char cmd[256];
    FILE *f = fopen("/tmp/bridge_input.txt", "w");
    fputs(input, f);
    fputc('\n', f);
    fclose(f);
    snprintf(cmd, sizeof cmd, "cd %s && timeout 10 ./%s < /tmp/bridge_input.txt 2>&1",
             dir, prog);
    FILE *p = popen(cmd, "r");
    size_t n = fread(out, 1, sizeof out - 1, p);
    out[n] = '\0';
    pclose(p);
    return out;
}

/* 傳送網頁檔案 */
static void serve_page(int fd, const char *path)
{
    static char buf[300000];
    char head[256];
    FILE *f = fopen(path, "rb");
    size_t n;
    if (!f) { reply(fd, "404 Not Found", "page not found"); return; }
    n = fread(buf, 1, sizeof buf, f);
    fclose(f);
    int h = snprintf(head, sizeof head,
                     "HTTP/1.1 200 OK\r\nContent-Type: text/html; charset=utf-8\r\n"
                     "Content-Length: %zu\r\nConnection: close\r\n\r\n", n);
    write(fd, head, h);
    write(fd, buf, n);
}

int main(void)
{
    int s = socket(AF_INET, SOCK_STREAM, 0), on = 1;
    struct sockaddr_in a = {0};
    setsockopt(s, SOL_SOCKET, SO_REUSEADDR, &on, sizeof on);
    a.sin_family = AF_INET;
    a.sin_port = htons(PORT);
    a.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    if (bind(s, (struct sockaddr *)&a, sizeof a) < 0 || listen(s, 8) < 0) {
        perror("bridge");
        return 1;
    }
    printf("Bridge ready. Open http://127.0.0.1:%d/ in a browser  (Ctrl+C to stop)\n", PORT);
    fflush(stdout);

    for (;;) {
        int c = accept(s, NULL, NULL);
        static char req[16384];
        int len = 0, k;
        char *body;
        if (c < 0) continue;
        /* 讀到標頭結束與完整的內容 */
        while (len < (int)sizeof req - 1 && (k = read(c, req + len, sizeof req - 1 - len)) > 0) {
            req[len += k] = '\0';
            body = strstr(req, "\r\n\r\n");
            if (body) {
                char *cl = strstr(req, "Content-Length:");
                int need = cl ? atoi(cl + 15) : 0;
                if ((int)strlen(body + 4) >= need) break;
            }
        }
        body = strstr(req, "\r\n\r\n");
        body = body ? body + 4 : "";

        if (strncmp(req, "OPTIONS", 7) == 0) {
            reply(c, "204 No Content", "");
        } else if (strncmp(req, "GET /ping", 9) == 0) {
            reply(c, "200 OK", "Cygwin64 bridge OK");
        } else if (strncmp(req, "GET / ", 6) == 0 || strncmp(req, "GET /q1.html", 12) == 0 ||
                   strncmp(req, "GET /q2.html", 12) == 0) {
            /* 直接提供網頁 (與 Google 網站上的內容相同)，在本機開啟就能和 Cygwin64 互動 */
            serve_page(c, req[5] == '/' || req[5] == ' ' ? "../site/index.html"
                          : req[6] == '1' ? "../site/q1.html" : "../site/q2.html");
        } else if (strncmp(req, "POST /q1", 8) == 0 || strncmp(req, "POST /q2", 8) == 0) {
            int q1 = req[7] == '1';
            if (!safe_input(body) || strlen(body) > 4000) {
                reply(c, "400 Bad Request", "input must contain numbers only");
            } else {
                printf("POST /q%c -> %s\n", q1 ? '1' : '2', q1 ? "./gaussj_main" : "./rk_ode");
                fflush(stdout);
                reply(c, "200 OK", run(q1 ? "../q1" : "../q2", q1 ? "gaussj_main" : "rk_ode", body));
            }
        } else {
            reply(c, "404 Not Found", "not found");
        }
        close(c);
    }
}
